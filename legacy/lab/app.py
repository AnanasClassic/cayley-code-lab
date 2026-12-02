"""Local browser UI for binary minimum-weight experiments."""

import argparse
from copy import deepcopy
import hashlib
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
import json
import os
from pathlib import Path
from random import Random
import shutil
import signal
import subprocess
from threading import Event, Lock, Thread, Timer
from time import perf_counter
from urllib.parse import urlsplit
from uuid import uuid4
import webbrowser

ROOT = Path(__file__).resolve().parent
RUNS = ROOT / "runs"
LOCK = Lock()
CANCEL = Event()
NEURAL_METHODS = ("resmlp", "resmlp_isd")
STATE = {"matrix": None, "H": None, "model": None, "exact": None, "search": None,
         "queries": [], "training_loss": [], "experiment": None, "job": None, "error": None}
MATRIX = None
STARTED = None
BEAM_TRACES = {}


def integer(data, key, low, high):
    value = data.get(key)
    if type(value) is not int or not low <= value <= high:
        raise ValueError(f"Поле «{key}» должно быть целым числом от {low} до {high}.")
    return value


def matrix_for(rows, columns, seed, generator="random", *, task="distance",
               query_count=8, query_seed=7):
    if generator == "plotkin":
        from plotkin import generate

        packed, construction = generate(rows, columns, seed)
    else:
        rng = Random(seed)
        nfree = columns - rows
        values = range(1, 1 << rows)
        a = rng.sample(values, nfree) if nfree <= len(values) else rng.choices(values, k=nfree)
        packed = [1 << i for i in range(rows)] + a
        construction = {}
    matrix = [[(c >> r) & 1 for c in packed] for r in range(rows)]
    data = ("[\n" + ",\n".join("  " + json.dumps(row) for row in matrix) + "\n]\n").encode()
    queries = Random(query_seed).sample(range(1, 1 << rows), query_count) if task == "syndrome" else []
    return {"columns": packed, "values": matrix, "json": data, "sha256": hashlib.sha256(data).hexdigest(),
            "rows": rows, "n": columns, "seed": seed, "generator": generator, "task": task,
            "query_count": len(queries), "query_seed": query_seed, "queries": queries, **construction}


def result_index(result, matrix):
    return result["query"] - 1 if matrix["task"] == "syndrome" else result["bit"] - matrix["rows"] - 1


def progress(value, message):
    with LOCK:
        if not CANCEL.is_set():
            STATE["job"].update(progress=max(0, min(1, value)), message=message)


def check_cancelled():
    if CANCEL.is_set():
        raise InterruptedError("Эксперимент остановлен.")


def phase(kind, message):
    with LOCK:
        check_cancelled()
        STATE["experiment"]["phase"] = kind
        STATE["job"].update(kind=kind, message=message, progress=0)


def run_child(command, timeout, inputs=None):
    check_cancelled()
    start = perf_counter()
    with subprocess.Popen(command, stdin=subprocess.PIPE, stdout=subprocess.PIPE,
                          stderr=subprocess.PIPE, text=True, start_new_session=True) as child:
        try:
            while True:
                check_cancelled()
                remaining = timeout - (perf_counter() - start)
                if remaining <= 0:
                    raise subprocess.TimeoutExpired(command, timeout)
                try:
                    stdout, stderr = child.communicate(input=inputs, timeout=min(0.2, remaining))
                    return subprocess.CompletedProcess(command, child.returncode, stdout, stderr)
                except subprocess.TimeoutExpired:
                    inputs = None
        except (InterruptedError, subprocess.TimeoutExpired):
            try:
                os.killpg(child.pid, signal.SIGKILL)
            except ProcessLookupError:
                pass
            child.communicate()
            raise


def exact_binary(name):
    source = ROOT / f"{name}.cpp"
    binary = RUNS / name
    RUNS.mkdir(exist_ok=True)
    if not binary.exists() or binary.stat().st_mtime < source.stat().st_mtime:
        progress(0.05, "Подготовка точного решателя")
        compiler = shutil.which("clang++") or shutil.which("g++")
        if not compiler:
            raise RuntimeError("Для точного решателя нужен компилятор C++20, например clang++.")
        temporary = RUNS / f"{name}.build"
        try:
            build = run_child([compiler, "-std=c++20", "-O3", str(source), "-o", str(temporary)], 60)
            if build.returncode:
                detail = (build.stderr.strip().splitlines() or ["Ошибка компиляции"])[0]
                raise RuntimeError("Не удалось собрать точный решатель. " + detail)
            temporary.replace(binary)
        finally:
            temporary.unlink(missing_ok=True)
    return binary


def systematic_exact(matrix):
    binary = exact_binary("exact")
    progress(0.35, "Вычисляем точные минимумы по свободным битам")
    rows, n = matrix["rows"], matrix["n"]
    inputs = f"{rows} {n - rows}\n" + " ".join(map(str, matrix["columns"][rows:])) + "\n"
    start = perf_counter()
    run = run_child([str(binary)], 120, inputs)
    run.check_returncode()
    seconds = perf_counter() - start
    exact = json.loads(run.stdout)
    exact["seconds"] = seconds
    return exact


def syndrome_exact(matrix):
    """Enumerate each affine coset when the explicit work limit permits it."""
    started = perf_counter()
    rows, free = matrix["rows"], matrix["n"] - matrix["rows"]
    queries = matrix["queries"]
    lower = [int(s != 0) for s in queries]
    upper = [s.bit_count() for s in queries]
    combinations = 1 << free
    weights = [None] * len(queries)
    completed = free <= 22 and combinations * len(queries) <= 20_000_000
    if completed:
        binary = exact_binary("syndrome_exact")
        inputs = (f"{rows} {free} {len(queries)}\n" +
                  " ".join(map(str, matrix["columns"][rows:])) + "\n" +
                  " ".join(map(str, queries)) + "\n")
        run = run_child([str(binary)], 120, inputs)
        run.check_returncode()
        answer = json.loads(run.stdout)
        weights = answer["weights"]
        lower, upper = weights.copy(), weights.copy()
    return dict(method="coset", weights=weights, lower_bounds=lower, upper_bounds=upper,
                lower_bound=min(lower), global_minimum=min(weights) if completed else None,
                cutoff=None, combinations=combinations if completed else 0,
                work_limit=20_000_000, seconds=perf_counter() - started)


def exact_job(matrix, config=None):
    config = config or {"method": "systematic"}
    method = config["method"]
    phase("exact", "Вычисляем границы по синдромам" if matrix["task"] == "syndrome"
          else "Brouwer–Zimmermann: перебираем слои" if method == "bz"
          else "Вычисляем точные минимумы по свободным битам")
    if matrix["task"] == "syndrome":
        exact = syndrome_exact(matrix)
    elif method == "bz":
        from bz import solve

        start = perf_counter()
        exact = solve(matrix["columns"], matrix["rows"], budget=config["budget"],
                      cancelled=CANCEL.is_set)
        exact["seconds"] = perf_counter() - start
    else:
        exact = systematic_exact(matrix)
    if matrix["task"] != "syndrome":
        exact["method"] = method
    known = matrix.get("known_distance") if matrix["task"] == "distance" else None
    if known is not None and (exact["lower_bound"] > known or exact["global_minimum"] not in (None, known)):
        raise RuntimeError("Ответ решателя расходится с расстоянием конструкции.")
    with LOCK:
        check_cancelled()
        STATE["exact"] = exact
        search = STATE["search"]
        if search is not None:
            hits = 0
            for row in search["results"]:
                reference = exact["weights"][result_index(row, matrix)]
                row["exact_weight"] = reference
                hits += reference is not None and row["weight"] == reference
            search["optimal"] = hits
            for row in search.get("baseline", ()):
                row["exact_weight"] = exact["weights"][result_index(row, matrix)]


def train_job(matrix, config):
    from engine import train

    phase("train", "Подготовка обучающих примеров")
    config = dict(config, seed=config.get("seed", matrix["seed"]), matrix_sha256=matrix["sha256"],
                  task=matrix["task"], held_out_syndromes=matrix["queries"])
    RUNS.mkdir(exist_ok=True)
    temporary = RUNS / "model.next.pt"

    def on_loss(sample):
        with LOCK:
            STATE["training_loss"].append(sample)

    try:
        model = train(matrix["columns"], matrix["rows"], config, temporary, progress,
                      cancelled=CANCEL.is_set, on_loss=on_loss)
        with LOCK:
            check_cancelled()
            temporary.replace(RUNS / "model.pt")
            STATE["model"] = model
    finally:
        temporary.unlink(missing_ok=True)


def search_job(matrix, config):
    method = config["method"]
    hybrid = method == "resmlp_isd"
    phase("search", "Поиск поправок Lee–Brickell" if method == "isd" and matrix["task"] == "syndrome"
          else "Проверяем строки и пары строк в базисах ядра" if method in {"isd", "resmlp_isd"}
          else "Декодирование синдромов" if matrix["task"] == "syndrome"
          else "Поиск по свободным битам")
    with LOCK:
        total = len(matrix["queries"]) if matrix["task"] == "syndrome" else matrix["n"] - matrix["rows"]
        current = dict(config, task=matrix["task"], seconds=0.0, completed=0, total=total,
                       results=[], optimal=0)
        BEAM_TRACES.clear()
        if method in {"resmlp", "popcount", "resmlp_isd"}:
            current["trace_run"] = uuid4().hex
        if hybrid:
            current.update(baseline=[], isd_seconds=None, beam_seconds=0.0, improved=0)
        STATE["search"] = current
        weights = STATE["exact"]["weights"] if STATE["exact"] is not None else None
    start = perf_counter()
    beam_start = None

    def with_reference(result):
        expected = None if weights is None else weights[result_index(result, matrix)]
        if expected is not None and result["weight"] is not None and result["weight"] < expected:
            raise RuntimeError("Найденный вес противоречит точному эталону.")
        return dict(result, exact_weight=expected)

    def on_baseline(baseline, seconds):
        nonlocal beam_start
        with LOCK:
            check_cancelled()
            current.update(baseline=[with_reference(result) for result in baseline],
                           isd_seconds=seconds, seconds=perf_counter() - start)
            STATE["job"].update(message="ISD готов · нейросеть ищет улучшения")
            beam_start = perf_counter()

    def on_result(result):
        with LOCK:
            if "beam_trace" in result:
                trace = result.pop("beam_trace")
                key = result["query"] if matrix["task"] == "syndrome" else result["bit"]
                BEAM_TRACES[key] = trace
                result["trace_key"] = key
            row = with_reference(result)
            current["optimal"] += row["weight"] is not None and row["weight"] == row["exact_weight"]
            current["results"].append(row)
            current["completed"] = len(current["results"])
            now = perf_counter()
            current["seconds"] = now - start
            if hybrid:
                current["improved"] += row["source"] == "beam"
                current["beam_seconds"] = now - beam_start
            if not CANCEL.is_set():
                STATE["job"].update(
                    progress=current["completed"] / current["total"],
                    message=f"Проверено стартов {current['completed']} из {current['total']}",
                )

    if matrix["task"] == "syndrome":
        from engine import search_syndromes

        checkpoint = RUNS / "model.pt" if method == "resmlp" else None
        search_syndromes(matrix["columns"], matrix["rows"], matrix["queries"],
                         config.get("width", 1), config.get("depth", 1),
                         "lee_brickell" if method == "isd" else method, checkpoint, on_result,
                         trials=config.get("trials", 32), seed=matrix["seed"],
                         cancelled=CANCEL.is_set, record_trace=True)
    elif method == "evolution":
        from evolution import search

        def on_progress(detail):
            progress(detail["rref_count"] / detail["rref_budget"],
                     f"Приведений матрицы {detail['rref_count']} из {detail['rref_budget']}")

        metadata = search(matrix["columns"], matrix["rows"], config["trials"], matrix["seed"],
                          on_result, cancelled=CANCEL.is_set, on_progress=on_progress)
        with LOCK:
            current["algorithm"] = metadata
    elif method == "isd":
        from isd import search

        search(matrix["columns"], matrix["rows"], config["trials"], matrix["seed"],
               on_result, cancelled=CANCEL.is_set)
    elif hybrid:
        from engine import search_with_isd

        try:
            search_with_isd(matrix["columns"], matrix["rows"], config["width"], config["depth"],
                            config["trials"], matrix["seed"], RUNS / "model.pt",
                            on_baseline, on_result, cancelled=CANCEL.is_set, record_trace=True)
        finally:
            with LOCK:
                now = perf_counter()
                current["seconds"] = now - start
                if beam_start is not None:
                    current["beam_seconds"] = now - beam_start
    else:
        from engine import search

        checkpoint = RUNS / "model.pt" if method == "resmlp" else None
        search(matrix["columns"], matrix["rows"], config["width"], config["depth"],
               method, checkpoint, on_result, cancelled=CANCEL.is_set, record_trace=True)


def experiment_job(matrix, exact_config, train_config, search_config):
    exact_job(matrix, exact_config)
    check_cancelled()
    if search_config["method"] in NEURAL_METHODS:
        train_job(matrix, train_config)
    check_cancelled()
    search_job(matrix, search_config)


def run_job(func, *args):
    outcome = "done"
    try:
        func(*args)
    except InterruptedError:
        outcome = "stopped"
    except (RuntimeError, ValueError, ImportError, OSError, subprocess.SubprocessError) as exc:
        outcome = "error"
        with LOCK:
            STATE["error"] = str(exc)
    except Exception as exc:
        outcome = "error"
        with LOCK:
            STATE["error"] = f"{type(exc).__name__} — {exc}"
        raise
    finally:
        with LOCK:
            if CANCEL.is_set() and outcome == "done":
                outcome = "stopped"
            STATE["experiment"].update(phase=outcome, seconds=perf_counter() - STARTED)
            STATE["job"] = None


def train_settings(data):
    architecture = data.get("architecture")
    if architecture not in ("mlp", "resmlp"):
        raise ValueError("Выберите MLP или ResMLP.")
    policy = data.get("target_policy", "walk")
    if policy not in ("walk", "min_bounds"):
        raise ValueError("Выберите способ вычисления обучающих меток.")
    sampling = data.get("sampling", "walks")
    if sampling not in ("walks", "uniform"):
        raise ValueError("Выберите способ генерации состояний.")
    if sampling == "uniform" and policy != "min_bounds":
        raise ValueError("Для равномерных синдромов нужны метки из верхних оценок.")
    settings = dict(architecture=architecture, hidden=integer(data, "hidden", 16, 256),
                    blocks=integer(data, "blocks", 1, 4) if architecture == "resmlp" else 0,
                    seconds=integer(data, "seconds", 1, 600), target_policy=policy, sampling=sampling,
                    teacher_trials=integer(dict(teacher_trials=data.get("teacher_trials", 0)),
                                           "teacher_trials", 0, 8),
                    teacher_order=integer(dict(teacher_order=data.get("teacher_order", 0)),
                                          "teacher_order", 0, 1))
    if "train_seed" in data:
        settings["seed"] = integer(data, "train_seed", 0, 2147483647)
    return settings


def search_settings(data, task="distance"):
    method = data.get("method")
    if method in ("isd", "evolution"):
        if method == "evolution" and task != "distance":
            raise ValueError("Эволюционный поиск вычисляет расстояние кода.")
        return dict(method=method, trials=integer(data, "trials", 1, 10000 if method == "evolution" else 1000))
    if method not in ("popcount", *NEURAL_METHODS):
        raise ValueError("Выберите способ ранжирования.")
    config = dict(method=method, width=integer(data, "width", 1, 16384),
                  depth=integer(data, "depth", 1, 32))
    if method == "resmlp_isd":
        if task != "distance":
            raise ValueError("Выберите нейросетевой поиск для декодирования синдрома.")
        config["trials"] = integer(data, "trials", 1, 1000)
    return config


def exact_settings(data):
    method = data.get("exact_method", "systematic")
    if method not in ("systematic", "bz"):
        raise ValueError("Выберите точный решатель.")
    return dict(method=method, budget=integer(data, "exact_budget", 1, 5000000)) if method == "bz" else dict(method=method)


def submit(action, data):
    global MATRIX, STARTED
    with LOCK:
        if action == "stop":
            if STATE["job"] is None:
                raise RuntimeError("Сейчас ничего не выполняется.")
            CANCEL.set()
            STATE["job"].update(stopping=True, message="Останавливаем эксперимент")
            return
        if STATE["job"] is not None:
            raise RuntimeError("Дождитесь завершения текущей операции.")
        if action in ("generate", "run"):
            rows = integer(data, "rows", 4, 48)
            columns = integer(data, "columns", rows + 2, rows + 48)
            seed = integer(data, "seed", 0, 2147483647)
            generator = data.get("generator", "random")
            if generator not in ("random", "plotkin"):
                raise ValueError("Выберите способ генерации матрицы.")
            task = data.get("task", "distance")
            if task not in ("distance", "syndrome"):
                raise ValueError("Выберите постановку задачи.")
            query_count = integer(dict(query_count=data.get("query_count", 8)),
                                  "query_count", 1, min(100, (1 << rows) - 3))
            query_seed = integer(dict(query_seed=data.get("query_seed", seed)),
                                 "query_seed", 0, 2147483647)
            exact_config = exact_settings(data)
            if action == "run":
                search_config = search_settings(data, task)
                train_config = train_settings(data) if search_config["method"] in NEURAL_METHODS else None
            MATRIX = matrix_for(rows, columns, seed, generator, task=task,
                                query_count=query_count, query_seed=query_seed)
            matrix_info = {key: value for key, value in MATRIX.items()
                           if key not in ("values", "json", "columns", "n", "queries")}
            STATE.update(matrix=dict(matrix_info, columns=columns),
                         H=MATRIX["values"], queries=[f"{s:x}" for s in MATRIX["queries"]],
                         exact=None, model=None, search=None, training_loss=[])
            kind, message = "exact", "Матрица сгенерирована"
            if action == "run":
                fn, args = experiment_job, (MATRIX, exact_config, train_config, search_config)
            else:
                fn, args = exact_job, (MATRIX, exact_config)
        else:
            if MATRIX is None:
                raise ValueError("Сначала сгенерируйте матрицу.")
            if action == "exact":
                kind, message, fn, args = "exact", "Подготовка точного эталона", exact_job, (MATRIX, exact_settings(data))
            elif action == "train":
                config = train_settings(data)
                STATE["training_loss"] = []
                STATE["search"] = None
                kind, message, fn, args = "train", "Подготовка обучающих примеров", train_job, (MATRIX, config)
            elif action == "search":
                config = search_settings(data, MATRIX["task"])
                if config["method"] in NEURAL_METHODS and STATE["model"] is None:
                    raise ValueError("Обучите модель или выберите луч по весу синдрома.")
                STATE["search"] = None
                kind, message, fn, args = "search", "Поиск по свободным битам", search_job, (MATRIX, config)
            else:
                raise ValueError("Неизвестная операция.")
        STATE["error"] = None
        CANCEL.clear()
        STARTED = perf_counter()
        STATE["job"] = dict(kind=kind, message=message, progress=0, stopping=False)
        STATE["experiment"] = dict(phase=kind, seconds=0.0)
    Thread(target=run_job, args=(fn, *args), daemon=True).start()


class Handler(BaseHTTPRequestHandler):
    def local_host(self):
        return self.headers.get("Host", "").partition(":")[0] in ("127.0.0.1", "localhost")

    def respond(self, status, body, content_type, filename=None):
        self.send_response(status)
        self.send_header("Content-Type", content_type)
        self.send_header("Content-Length", str(len(body)))
        self.send_header("Cache-Control", "no-store")
        self.send_header("X-Content-Type-Options", "nosniff")
        if filename:
            self.send_header("Content-Disposition", f'attachment; filename="{filename}"')
        self.end_headers()
        self.wfile.write(body)

    def json(self, status, value, filename=None):
        body = json.dumps(value, ensure_ascii=False, indent=2 if filename else None).encode()
        self.respond(status, body, "application/json; charset=utf-8", filename)

    def do_GET(self):
        if not self.local_host():
            self.json(403, {"error": "Откройте лабораторию по локальному адресу."})
            return
        route = urlsplit(self.path).path
        if route == "/theory.pdf":
            self.respond(200, (ROOT / "theory.pdf").read_bytes(), "application/pdf")
            return
        if route in {"/beam_trace.js", "/beam_example.json"}:
            mime = "application/javascript" if route.endswith(".js") else "application/json"
            self.respond(200, (ROOT / route[1:]).read_bytes(), mime + "; charset=utf-8")
            return
        if route.startswith("/api/beam-trace/"):
            parts = route.split("/")
            with LOCK:
                run = STATE["search"] or {}
                trace = (BEAM_TRACES.get(int(parts[4])) if len(parts) == 5
                         and parts[3] == run.get("trace_run") and parts[4].isascii()
                         and parts[4].isdigit() and len(parts[4]) <= 3 else None)
            if trace is None:
                self.json(404, {"error": "Маршрут недоступен."})
            else:
                self.json(200, trace)
            return
        if route == "/":
            self.respond(200, (ROOT / "index.html").read_bytes(), "text/html; charset=utf-8")
            return
        with LOCK:
            snapshot = deepcopy(STATE)
            if route == "/api/export" and (snapshot["search"] or {}).get("trace_run"):
                snapshot["search"]["beam_traces"] = dict(BEAM_TRACES)
            matrix = MATRIX
            checkpoint = ((RUNS / "model.pt").read_bytes()
                          if route == "/api/checkpoint" and snapshot["model"] is not None else None)
            if snapshot["job"] is not None:
                snapshot["experiment"]["seconds"] = perf_counter() - STARTED
        if route == "/api/state":
            self.json(200, snapshot)
        elif route == "/api/matrix" and matrix is not None:
            self.respond(200, matrix["json"], "application/json", "matrix.json")
        elif route == "/api/export" and matrix is not None:
            self.json(200, snapshot, "cayley-lab-results.json")
        elif checkpoint is not None:
            self.respond(200, checkpoint, "application/octet-stream", "cayley-model.pt")
        else:
            self.json(404, {"error": "Нет данных для этой страницы."})

    def do_POST(self):
        if not self.local_host():
            self.json(403, {"error": "Откройте лабораторию по локальному адресу."})
            return
        route = urlsplit(self.path).path
        if route not in ("/api/generate", "/api/exact", "/api/train", "/api/search", "/api/run", "/api/stop"):
            self.json(404, {"error": "Неизвестная операция."})
            return
        try:
            if self.headers.get_content_type() != "application/json":
                raise ValueError("Ожидается запрос в формате JSON.")
            origin = self.headers.get("Origin")
            if origin and origin != f"http://{self.headers.get('Host')}":
                raise ValueError("Запросы разрешены только из интерфейса лаборатории.")
            size = int(self.headers.get("Content-Length", "0"))
            if not 1 <= size <= 4096:
                raise ValueError("Некорректный размер запроса.")
            data = json.loads(self.rfile.read(size))
            if not isinstance(data, dict):
                raise ValueError("Ожидаются настройки в виде объекта JSON.")
            submit(route.rsplit("/", 1)[-1], data)
        except (ValueError, OverflowError) as exc:
            self.json(400, {"error": str(exc)})
        except RuntimeError as exc:
            self.json(409, {"error": str(exc)})
        else:
            self.json(202, {"ok": True})


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--port", type=int, default=8765)
    parser.add_argument("--no-browser", action="store_true")
    args = parser.parse_args()
    with ThreadingHTTPServer(("127.0.0.1", args.port), Handler) as server:
        url = f"http://127.0.0.1:{server.server_port}/"
        print(f"Cayley Lab  ·  {url}", flush=True)
        if not args.no_browser:
            Timer(0.2, webbrowser.open, args=(url,)).start()
        try:
            server.serve_forever()
        except KeyboardInterrupt:
            pass


if __name__ == "__main__":
    main()
