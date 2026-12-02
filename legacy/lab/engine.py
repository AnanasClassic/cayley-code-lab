"""CPU diffusion training and anchored syndrome beam search."""

import json
import os
from pathlib import Path
from tempfile import NamedTemporaryFile
from time import perf_counter

import numpy as np
import torch
from torch import nn
from beam_trace import BeamTrace

from cayleypy_pilgrim_model import Pilgrim


WALK_DEPTH = 16
WALK_BATCH = 16_384
TRAIN_POOL = 1_000_000
TRAIN_BATCH = 2048
SCORE_BATCH = 16_384
CPU_THREADS = 4


def systematic_columns(columns, rows):
    if not 2 <= rows <= 64 or not 1 <= len(columns) - rows <= 64 or len(columns) > 96:
        raise ValueError("Матрица выходит за пределы поддерживаемых размеров")
    if any(not 0 <= column < 1 << rows for column in columns):
        raise ValueError("Синдром столбца выходит за пределы ранга матрицы")
    units = np.left_shift(np.uint64(1), np.arange(rows, dtype=np.uint64))
    packed = np.asarray(columns, dtype=np.uint64)
    if not np.array_equal(packed[:rows], units):
        raise ValueError("Ожидается систематическая форма H = [I | A]")
    return packed, units


def check_cancelled(cancelled):
    if cancelled is not None and cancelled():
        raise InterruptedError("Эксперимент остановлен.")


def sample_walks(moves, count, rng, cancelled=None):
    """Sample walks from zero with distinct XOR moves along each path."""
    # Equal nonzero columns induce the same move; zero columns are self-loops.
    moves = np.unique(moves)
    moves = moves[moves != 0]
    max_depth = min(WALK_DEPTH, len(moves))
    if max_depth == 0:
        raise ValueError("Для обучения нужны ненулевые ходы")
    depths = rng.integers(1, max_depth + 1, size=count, dtype=np.uint8)
    syndromes = np.zeros(count, dtype=np.uint64)
    positions = np.arange(len(moves), dtype=np.uint8)
    for start in range(0, count, WALK_BATCH):
        check_cancelled(cancelled)
        end = min(start + WALK_BATCH, count)
        current = syndromes[start:end]
        depth_limits = depths[start:end]
        row = np.arange(len(current))
        order = np.broadcast_to(positions, (len(current), len(moves))).copy()
        # Partial Fisher–Yates shuffle, one independent row per walk.
        for step in range(max_depth):
            choice = rng.integers(step, len(moves), size=len(current), dtype=np.uint8)
            selected = order[row, choice]
            order[row, choice] = order[:, step]
            active = depth_limits > step
            current[active] ^= moves[selected[active]]
    return syndromes, depths, max_depth


def training_pool(columns, rows, units, rng, cancelled=None, *, task="distance",
                  target_policy="walk", teacher_trials=0, teacher_order=1,
                  teacher_seed=0, held_out_syndromes=(), sampling="walks", statistics=None):
    if task not in {"distance", "syndrome"} or target_policy not in {"walk", "min_bounds"}:
        raise ValueError("Недопустимая задача или способ получения меток.")
    count = min(TRAIN_POOL, 1 << min(rows + 4, 20))
    moves = columns if task == "syndrome" else columns[:-1]
    if sampling == "uniform":
        from decoders import syndrome_weights

        if task != "syndrome" or target_policy != "min_bounds":
            raise ValueError("Равномерные синдромы требуют меток из верхних границ.")
        syndromes = rng.integers(1, 1 << rows, count, dtype=np.uint64)
        depths = syndrome_weights(syndromes)
        max_depth = None
    elif sampling == "walks":
        syndromes, depths, max_depth = sample_walks(moves, count, rng, cancelled)
    else:
        raise ValueError("Выберите прогулки или равномерные синдромы.")

    nonzero = syndromes != 0
    held_out = np.asarray(held_out_syndromes if task == "syndrome" else columns[rows:], dtype=np.uint64)
    keep = nonzero & ~np.isin(syndromes, held_out)
    starts_held_out = bool(np.count_nonzero(keep) >= 2)
    if not starts_held_out and task == "distance":
        # Very small syndrome spaces can be entirely covered by the starts.
        keep = nonzero
    syndromes, depths = syndromes[keep], depths[keep]
    check_cancelled(cancelled)
    if len(syndromes) < 2:
        raise ValueError("После исключения стартовых синдромов не осталось учебных примеров")
    # Different subsets can reach the same syndrome. Use the shortest observed
    # path as its label while keeping the sampled frequency of the syndrome.
    states, indices = np.unique(syndromes, return_inverse=True)
    best_depth = np.full(len(states), rows if max_depth is None else max_depth, dtype=np.uint8)
    np.minimum.at(best_depth, indices, depths)
    if target_policy == "min_bounds":
        from decoders import upper_bound_labels

        best_depth, details = upper_bound_labels(
            moves, rows, states, best_depth, trials=teacher_trials, seed=teacher_seed,
            order=teacher_order, cancelled=cancelled,
            initial_source="syndrome_weight" if sampling == "uniform" else "walk",
        )
        if statistics is not None:
            statistics.update(details, population="distinct_syndromes")
    features = torch.from_numpy(((syndromes[:, None] & units) != 0).astype(np.float32))
    labels = torch.from_numpy(best_depth[indices].astype(np.float32))
    return features, labels, len(states), starts_held_out, max_depth


def save_checkpoint(model, checkpoint, samples, metadata, cancelled=None):
    checkpoint = Path(checkpoint)
    license_text = Path(__file__).with_name("CAYLEYPY_LICENSE").read_text(encoding="utf-8")
    extra_files = {"metadata.json": json.dumps(metadata), "CAYLEYPY_LICENSE": license_text}
    with NamedTemporaryFile(dir=checkpoint.parent, prefix=".training-", suffix=".pt", delete=False) as file:
        temp_path = Path(file.name)
    try:
        with torch.no_grad():
            traced = torch.jit.trace(model.eval(), samples[:4])
            torch.jit.save(traced, str(temp_path), _extra_files=extra_files)
            restored = torch.jit.load(str(temp_path), map_location="cpu").eval()
            torch.testing.assert_close(restored(samples), model(samples))
        check_cancelled(cancelled)
        os.replace(temp_path, checkpoint)
    finally:
        temp_path.unlink(missing_ok=True)


def train(columns, rows, config, checkpoint, report, *, cancelled=None, on_loss=None):
    """Fit a Pilgrim scorer for the given CPU time budget and save it atomically."""
    columns, units = systematic_columns(columns, rows)
    architecture, hidden = config["architecture"], config["hidden"]
    blocks = config["blocks"] if architecture == "resmlp" else 0
    seconds, seed = config["seconds"], config["seed"]
    task = config.get("task", "distance")
    target_policy = config.get("target_policy", "walk")
    teacher_trials = config.get("teacher_trials", 0)
    if architecture not in {"resmlp", "mlp"} or hidden < 1 or not 0 <= blocks <= 8:
        raise ValueError("Недопустимая архитектура модели")
    if not 0 < seconds < float("inf") or not 0 <= seed < 1 << 63:
        raise ValueError("Недопустимый бюджет обучения или seed")
    if type(teacher_trials) is not int or not 0 <= teacher_trials <= 1000:
        raise ValueError("Недопустимое число информационных множеств учителя")

    torch.set_num_threads(CPU_THREADS)
    torch.manual_seed(seed)
    report(0.0, "Генерируем случайные прогулки")
    data_start = perf_counter()
    target_statistics = {}
    features, labels, distinct, starts_held_out, max_depth = training_pool(
        columns, rows, units, np.random.default_rng(seed), cancelled,
        task=task, target_policy=target_policy, teacher_trials=teacher_trials,
        teacher_order=config.get("teacher_order", 1), teacher_seed=config.get("teacher_seed", seed),
        held_out_syndromes=config.get("held_out_syndromes", ()),
        sampling=config.get("sampling", "walks"), statistics=target_statistics,
    )
    data_seconds = perf_counter() - data_start
    model = Pilgrim(state_size=rows, hd1=hidden, hd2=hidden, nrd=blocks,
                    dropout_rate=0, num_classes=2)
    optimizer = torch.optim.AdamW(model.parameters(), lr=0.001)
    steps = presentations = boundary_presentations = 0
    start = last_report = perf_counter()
    last_loss = None
    report(0.0, f"Обучение на CPU · {distinct:,} разных синдромов".replace(",", " "))
    while True:
        check_cancelled(cancelled)
        rows_in_epoch = torch.randperm(len(features))
        for batch in rows_in_epoch.split(TRAIN_BATCH):
            check_cancelled(cancelled)
            if len(batch) < 2:
                continue
            optimizer.zero_grad(set_to_none=True)
            batch_features, batch_labels = features[batch], labels[batch]
            if task == "syndrome":
                # Include the known boundary D_H(0)=0 in each mixed batch.
                boundary_count = max(1, len(batch) // 32)
                batch_features = torch.cat((batch_features, torch.zeros((boundary_count, rows))))
                batch_labels = torch.cat((batch_labels, torch.zeros(boundary_count)))
                boundary_presentations += boundary_count
            loss = nn.functional.mse_loss(model(batch_features), batch_labels)
            loss.backward()
            optimizer.step()
            steps += 1
            presentations += len(batch)
            now = perf_counter()
            if on_loss is not None and (last_loss is None or now - last_loss >= 0.35):
                on_loss({"seconds": now - start, "loss": loss.item()})
                last_loss = now
            if now - last_report >= 1:
                report(min(0.99, (now - start) / seconds), f"Обучение на CPU · {steps} шагов")
                last_report = now
            if now - start >= seconds:
                break
        if perf_counter() - start >= seconds:
            break

    check_cancelled(cancelled)
    if on_loss is not None and now != last_loss:
        on_loss({"seconds": now - start, "loss": loss.item()})

    metadata = {
        "architecture": architecture,
        "hidden": hidden,
        "blocks": blocks,
        "parameters": sum(parameter.numel() for parameter in model.parameters()),
        "seconds": perf_counter() - start,
        "data_seconds": data_seconds,
        "distinct": distinct,
        "train_examples": len(features),
        "starts_held_out": starts_held_out,
        "presentations": presentations,
        "steps": steps,
        "loss": loss.item(),
        "matrix_sha256": config["matrix_sha256"],
        "columns_uint64": columns.tolist(),
        "training_blocked_bit_one_based": len(columns),
        "task": task,
        "target_policy": target_policy,
        "sampling": config.get("sampling", "walks"),
        "target_statistics": target_statistics,
        "boundary_presentations": boundary_presentations,
        "seed": seed,
        "teacher_seed": config.get("teacher_seed", seed),
        "walk_depth": max_depth,
        "walk_sampling": None if config.get("sampling") == "uniform" else "distinct_nonzero_syndrome_moves",
        "label_policy": "shortest_sampled_path_per_syndrome",
        "source": "https://github.com/khoruzhii/cayleypy-cube/blob/main/pilgrim/model.py",
    }
    if task == "syndrome":
        metadata["training_blocked_bit_one_based"] = None
        metadata["query_states_held_out"] = starts_held_out
        metadata["held_out_syndromes_hex"] = [
            f"{int(s):0{(rows + 3) // 4}x}" for s in config.get("held_out_syndromes", ())
        ]
    if target_policy == "min_bounds":
        metadata["label_policy"] = "minimum_verified_upper_bounds"
    report(0.99, "Сохраняем и проверяем чекпоинт")
    save_checkpoint(model, checkpoint, features[:8], metadata, cancelled)
    return metadata


def load_checkpoint(checkpoint, columns, task="distance"):
    metadata_file = {"metadata.json": ""}
    model = torch.jit.load(str(checkpoint), map_location="cpu", _extra_files=metadata_file).eval()
    metadata = json.loads(metadata_file["metadata.json"] or "{}")
    if metadata.get("columns_uint64") != columns.tolist():
        raise ValueError("Чекпоинт обучен для другой матрицы")
    if metadata.get("task", "distance") != task:
        raise ValueError("Чекпоинт обучен для другой постановки задачи")
    return model


def scores_for(states, units, model, cancelled=None):
    if model is None and hasattr(np, "bitwise_count"):
        return np.bitwise_count(states)
    if model is None:
        return np.count_nonzero(states[:, None] & units, axis=1)

    scores = np.empty(len(states), dtype=np.float32)
    for offset in range(0, len(states), SCORE_BATCH):
        check_cancelled(cancelled)
        batch = states[offset:offset + SCORE_BATCH]
        features = torch.from_numpy(((batch[:, None] & units) != 0).astype(np.float32))
        scores[offset:offset + len(batch)] = model(features).numpy().ravel()
    if not np.isfinite(scores).all():
        raise ValueError("Модель вернула некорректную оценку синдрома")
    return scores


def top_indices(scores, width):
    if len(scores) <= width:
        return np.argsort(scores, kind="stable")
    threshold = np.partition(scores, width - 1)[width - 1]
    better = np.flatnonzero(scores < threshold)
    ties = np.flatnonzero(scores == threshold)[:width - len(better)]
    better = better[np.argsort(scores[better], kind="stable")]
    return np.concatenate((better, ties))


def checked_word(columns, rows, anchor, left, right):
    tail = int(left) | (int(right) << rows)
    if tail & (1 << anchor):
        raise RuntimeError("Найденный путь повторно использует фиксированный бит")
    word = tail | (1 << anchor)
    syndrome = 0
    remaining = word
    while remaining:
        bit = remaining & -remaining
        syndrome ^= int(columns[bit.bit_length() - 1])
        remaining ^= bit
    if syndrome:
        raise RuntimeError("Найденный вектор не принадлежит ядру матрицы")
    return word.bit_count(), f"{word:0{(len(columns) + 3) // 4}x}"


def _beam_path(columns, rows, units, start, indices, width, depth, model, cancelled, trace=None):
    """Return parity masks of moves reaching zero, or a budget miss."""
    if start == 0:
        if trace is not None:
            trace.finish("goal")
        return np.uint64(0), np.uint64(0), 0
    moves = columns[indices]
    in_left = indices < rows
    left_moves = np.left_shift(np.uint64(1), np.where(in_left, indices, 0)) * in_left
    right_positions = np.where(in_left, np.uint64(rows), indices) - np.uint64(rows)
    right_moves = np.left_shift(np.uint64(1), right_positions) * ~in_left
    frontier = np.array([start], dtype=np.uint64)
    left = np.zeros(1, dtype=np.uint64)
    right = np.zeros(1, dtype=np.uint64)
    visited = frontier.copy()

    for step in range(1, depth + 1):
        check_cancelled(cancelled)
        candidates = (frontier[:, None] ^ moves).ravel()
        hits = np.flatnonzero(candidates == 0)
        if len(hits):
            parent, action = divmod(int(hits[0]), len(moves))
            if trace is not None:
                trace.finish("goal", parent, indices[action], len(candidates))
            return left[parent] ^ left_moves[action], right[parent] ^ right_moves[action], step

        states, first = np.unique(candidates, return_index=True)
        keep = ~np.isin(states, visited)
        states, first = states[keep], first[keep]
        if not len(states):
            if trace is not None:
                trace.finish("exhausted", generated=len(candidates))
            return None
        chosen = top_indices(scores_for(states, units, model, cancelled), width)
        parents, actions = np.divmod(first[chosen], len(moves))
        left = left[parents] ^ left_moves[actions]
        right = right[parents] ^ right_moves[actions]
        frontier = states[chosen]
        if trace is not None:
            trace.retain(parents, indices[actions], left, right, len(candidates), len(states))
        visited = np.concatenate((visited, frontier))
    if trace is not None:
        trace.finish("depth_limit")
    return None


def search_anchor(columns, rows, units, anchor, width, depth, model, cancelled=None, trace=None):
    start_time = perf_counter()
    path = _beam_path(columns, rows, units, columns[anchor],
                      np.delete(np.arange(len(columns), dtype=np.uint64), anchor),
                      width, depth, model, cancelled, trace)
    weight, witness = (None, None) if path is None else checked_word(
        columns, rows, anchor, path[0], path[1]
    )
    result = {"bit": anchor + 1, "weight": weight, "witness": witness,
              "seconds": perf_counter() - start_time}
    if trace is not None:
        result["beam_trace"] = trace.data
    return result


@torch.no_grad()
def search_syndromes(columns, rows, syndromes, width, depth, method, checkpoint, on_result,
                     *, trials=32, seed=0, cancelled=None, record_trace=False):
    """Decode supplied syndromes with all coordinate flips available."""
    from decoders import prepare_information_sets, solve_syndrome, verify_correction

    if method not in {"resmlp", "popcount", "prange", "lee_brickell"} or width < 1 or depth < 1:
        raise ValueError("Недопустимые настройки декодирования.")
    if method == "resmlp" and checkpoint is None:
        raise ValueError("Сначала обучите модель для декодирования синдромов.")
    if any(type(s) is not int or not 0 <= s < 1 << rows for s in syndromes):
        raise ValueError("Синдром выходит за пределы ранга матрицы.")
    columns, units = systematic_columns(columns, rows)
    torch.set_num_threads(CPU_THREADS)
    model = load_checkpoint(checkpoint, columns, task="syndrome") if method == "resmlp" else None
    setup_start = perf_counter()
    prepared = prepare_information_sets(columns, rows, trials, seed, cancelled=cancelled) if method in {
        "prange", "lee_brickell"
    } else None
    setup_seconds = perf_counter() - setup_start
    indices = np.arange(len(columns), dtype=np.uint64)
    for query, syndrome in enumerate(syndromes, start=1):
        check_cancelled(cancelled)
        started = perf_counter()
        if prepared is not None:
            result = solve_syndrome(columns, rows, syndrome, order=0 if method == "prange" else 1,
                                    information_sets=prepared, cancelled=cancelled)
        else:
            trace = BeamTrace(columns, rows, syndrome) if record_trace else None
            path = _beam_path(columns, rows, units, syndrome, indices, width, depth, model, cancelled, trace)
            weight, witness = (None, None) if path is None else verify_correction(
                columns, rows, syndrome, int(path[0]) | (int(path[1]) << rows)
            )
            result = {"weight": weight, "witness": witness, "source": method,
                      "path_steps": None if path is None else path[2]}
            if trace is not None:
                result["beam_trace"] = trace.data
        result.update(query=query, syndrome_hex=f"{syndrome:0{(rows + 3) // 4}x}",
                      seconds=perf_counter() - started + (setup_seconds if query == 1 else 0.0),
                      setup_seconds=setup_seconds if query == 1 else 0.0)
        on_result(result)


@torch.no_grad()
def search(columns, rows, width, depth, method, checkpoint, on_result, *, cancelled=None, record_trace=False):
    """Emit one verified candidate per free coordinate, or a budget miss."""
    if method not in {"resmlp", "popcount"} or width < 1 or depth < 1:
        raise ValueError("Недопустимые настройки поиска")
    if method == "resmlp" and checkpoint is None:
        raise ValueError("Сначала обучите модель для этой матрицы")
    columns, units = systematic_columns(columns, rows)
    torch.set_num_threads(CPU_THREADS)
    model = load_checkpoint(checkpoint, columns) if method == "resmlp" else None
    for anchor in range(rows, len(columns)):
        check_cancelled(cancelled)
        trace = BeamTrace(columns, rows, columns[anchor], 1 << anchor) if record_trace else None
        on_result(search_anchor(columns, rows, units, anchor, width, depth, model, cancelled, trace))


def search_with_isd(columns, rows, width, depth, trials, seed, checkpoint,
                    on_baseline, on_result, *, cancelled=None, record_trace=False):
    """Keep a verified ISD incumbent unless the neural beam finds a lighter word."""
    from isd import search as isd_search

    baseline = []
    started = perf_counter()
    isd_search(columns, rows, trials, seed, baseline.append, cancelled=cancelled)
    on_baseline(baseline, perf_counter() - started)
    incumbents = {row["bit"]: row for row in baseline}

    def compare(beam):
        initial = incumbents[beam["bit"]]
        improved = beam["weight"] is not None and beam["weight"] < initial["weight"]
        winner = beam if improved else initial
        result = dict(winner, seconds=beam["seconds"], isd_weight=initial["weight"],
                      beam_weight=beam["weight"], beam_witness=beam["witness"],
                      source="beam" if improved else "isd")
        if record_trace:
            result["beam_trace"] = beam["beam_trace"]
        on_result(result)

    search(columns, rows, width, depth, "resmlp", checkpoint, compare, cancelled=cancelled,
           record_trace=record_trace)
