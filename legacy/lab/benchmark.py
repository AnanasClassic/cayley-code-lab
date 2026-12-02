"""Paired syndrome-decoding comparisons on frozen matrices and query seeds."""

import argparse
from hashlib import sha256
import json
from pathlib import Path
from time import perf_counter

import app
from decoders import verify_correction
from engine import search_syndromes, train


def size(value):
    try:
        rows, columns = map(int, value.lower().split("x"))
    except ValueError as exc:
        raise argparse.ArgumentTypeError("Ожидается размер r x n, например 48x96.") from exc
    if not 4 <= rows <= 48 or not rows + 2 <= columns <= min(rows + 48, 96):
        raise argparse.ArgumentTypeError("Поддерживаются r=4..48 и от 2 до 48 свободных битов.")
    return rows, columns


def save(path, value):
    temporary = path.with_suffix(".next.json")
    temporary.write_text(json.dumps(value, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    temporary.replace(path)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sizes", nargs="+", type=size, default=[(16, 32), (48, 96)])
    parser.add_argument("--seeds", nargs="+", type=int, default=[7, 11])
    parser.add_argument("--query-seed", type=int, default=101)
    parser.add_argument("--train-seed", type=int, default=7)
    parser.add_argument("--queries", type=int, default=4)
    parser.add_argument("--seconds", type=float, default=10)
    parser.add_argument("--width", type=int, default=4096)
    parser.add_argument("--depth", type=int, default=16)
    parser.add_argument("--trials", type=int, default=32)
    parser.add_argument("--teacher-trials", type=int, default=2)
    parser.add_argument("--teacher-order", type=int, choices=(0, 1), default=1)
    parser.add_argument("--targets", nargs="+", choices=("walk", "min_bounds", "uniform"),
                        default=["walk", "min_bounds", "uniform"])
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    if not 1 <= args.queries <= min(100, (1 << min(r for r, _ in args.sizes)) - 3):
        parser.error("Недопустимое число запросов.")
    if not args.seconds > 0 or not 1 <= args.width <= 16384 or not 1 <= args.depth <= 32:
        parser.error("Недопустимый бюджет обучения или поиска.")
    if not 1 <= args.trials <= 1000 or not 0 <= args.teacher_trials <= 8:
        parser.error("Недопустимое число информационных множеств.")
    if any(not 0 <= seed <= 2147483647 for seed in (*args.seeds, args.query_seed, args.train_seed)):
        parser.error("Seed должен лежать между 0 и 2147483647.")
    args.output.mkdir(parents=True, exist_ok=False)
    report = {"settings": {k: v for k, v in vars(args).items() if k != "output"}, "cases": []}
    path = args.output / "results.json"
    started = perf_counter()
    for rows, columns in args.sizes:
        for seed in args.seeds:
            matrix = app.matrix_for(rows, columns, seed, task="syndrome",
                                    query_count=args.queries, query_seed=args.query_seed)
            case = {"r": rows, "n": columns, "matrix_seed": seed,
                    "matrix_sha256": matrix["sha256"], "H": matrix["values"],
                    "query_seed": args.query_seed, "queries": [f"{s:x}" for s in matrix["queries"]],
                    "query_sha256": sha256(json.dumps(matrix["queries"]).encode()).hexdigest(),
                    "methods": []}
            report["cases"].append(case)
            app.STATE["job"] = {}
            case["reference"] = app.syndrome_exact(matrix)
            app.STATE["job"] = None
            for method in ("lee_brickell", "popcount", *args.targets):
                print(f"{rows}x{columns} seed={seed} method={method}", flush=True)
                record = {"method": method, "results": []}
                case["methods"].append(record)
                checkpoint = None
                if method in args.targets:
                    checkpoint = args.output / f"r{rows}_n{columns}_seed{seed}_{method}.pt"
                    config = dict(task="syndrome", architecture="resmlp", hidden=128, blocks=3,
                                  seconds=args.seconds, seed=args.train_seed,
                                  matrix_sha256=matrix["sha256"],
                                  target_policy="min_bounds" if method == "uniform" else method,
                                  sampling="uniform" if method == "uniform" else "walks",
                                  teacher_trials=args.teacher_trials if method != "walk" else 0,
                                  teacher_order=args.teacher_order, held_out_syndromes=matrix["queries"])
                    record["training"] = train(matrix["columns"], rows, config, checkpoint,
                                               lambda *_: None)
                search_started = perf_counter()
                report_io_seconds = 0.0

                def on_result(result):
                    nonlocal report_io_seconds
                    if result["weight"] is not None:
                        checked, _ = verify_correction(matrix["columns"], rows,
                                                      int(result["syndrome_hex"], 16),
                                                      int(result["witness"], 16))
                        assert checked == result["weight"]
                    record["results"].append(result)
                    saved_at = perf_counter()
                    save(path, report)
                    report_io_seconds += perf_counter() - saved_at

                search_syndromes(matrix["columns"], rows, matrix["queries"], args.width, args.depth,
                                 "resmlp" if checkpoint else method, checkpoint, on_result,
                                 trials=args.trials, seed=seed)
                record["wall_seconds"] = perf_counter() - search_started
                record["report_io_seconds"] = report_io_seconds
                record["seconds"] = record["wall_seconds"] - report_io_seconds
                record["query_seconds"] = sum(row["seconds"] for row in record["results"])
                record["valid"] = sum(row["weight"] is not None for row in record["results"])
                record["optimal"] = sum(
                    expected is not None and result["weight"] == expected
                    for result, expected in zip(record["results"], case["reference"]["weights"])
                )
                save(path, report)
    report["seconds"] = perf_counter() - started
    save(path, report)
    print(path.resolve(), flush=True)


if __name__ == "__main__":
    main()
