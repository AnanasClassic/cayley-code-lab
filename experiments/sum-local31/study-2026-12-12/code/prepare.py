#!/usr/bin/env python3
"""Materialize and freeze the original-coordinate benchmark inputs."""
import hashlib
import json
import math
import random
import sys
import zipfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
DEV = "BZ_23 H-100 H-111 AJ_60 CT_109".split()
TEST = "BZ_20 BZ_21 BZ_22 BZ_24 H-102 H-206 H-208 CT_127 AJ_80 AJ_95 PK_31".split()
DIMS = [(200, 100), (192, 96), (224, 112), (224, 136)]

def digest(data):
    return hashlib.sha256(data).hexdigest()

def canonical(data):
    lines = data.decode().splitlines()
    n = len(lines[0])
    rows = [int(x, 2) for x in lines]
    rank = 0
    for bit in reversed(range(n)):
        pivot = next((i for i in range(rank, len(rows)) if rows[i] >> bit & 1), None)
        if pivot is None:
            continue
        rows[rank], rows[pivot] = rows[pivot], rows[rank]
        for j in range(len(rows)):
            if j != rank and rows[j] >> bit & 1:
                rows[j] ^= rows[rank]
        rank += 1
    return n, rank, digest("\n".join(f"{r:0{n}b}" for r in rows[:rank]).encode())

def random_data(n, k, seed):
    rng = random.Random(seed)
    r = n - k
    while True:
        data = "".join(f"{rng.getrandbits(n):0{n}b}\n" for _ in range(r)).encode()
        if canonical(data)[1] == r:
            return data

def dense_target(n, k):
    cumul = 0
    for w in range(1, n + 1):
        cumul += math.comb(n, w)
        if cumul * ((1 << k) - 1) >= 4 * ((1 << n) - 1):
            return w

def write_case(entries, name, data, stage, family, source, target=None, kind=None):
    n, rank, reduced_hash = canonical(data)
    if reduced_hash in {x["rref_sha256"] for x in entries}:
        raise ValueError(f"duplicate code: {name}")
    dest = HERE / "inputs" / f"{name}.txt"
    dest.write_bytes(data)
    lines = data.decode().splitlines()
    coords = [(i, j) for i, row in enumerate(lines, 1) for j, b in enumerate(row, 1) if b == "1"]
    with dest.with_suffix(".mtx").open("w") as f:
        f.write(f"%%MatrixMarket matrix coordinate integer general\n{len(lines)} {n} {len(coords)}\n")
        f.writelines(f"{i} {j} 1\n" for i, j in coords)
    entries.append(dict(id=name, stage=stage, family=family, n=n, k=n-rank, rows=len(lines),
                        density=len(coords)/len(lines)/n, target=target, target_kind=kind,
                        sha256=digest(data), rref_sha256=reduced_hash, source=source))

def main():
    (HERE / "inputs").mkdir(exist_ok=True)
    entries = []
    with zipfile.ZipFile(sys.argv[1]) as archive:
        refs = {x["id"]: x for x in json.loads(archive.read("benchmarks.json"))}
        for stage, names in [("smoke", ["QR200"]), ("dev", DEV), ("test", TEST)]:
            for name in names:
                ref = refs[name]
                data = archive.read(f"H/{name}.txt")
                if digest(data) != ref["H_sha256"]:
                    raise ValueError(f"archive hash mismatch: {name}")
                write_case(entries, name, data, stage, ref["group"], "benchmarks.zip",
                           ref["reference"], "exact" if ref["exact"] else "published_bound")
    write_case(entries, "fresh00", Path(sys.argv[2]).read_bytes(), "smoke", "Dense", "mentor.zip", 23, "known_bound")
    for stage, count, base in [("dev", 4, 61938210), ("test", 8, 71938210)]:
        for index in range(count):
            n, k = DIMS[index % len(DIMS)]
            seed = base + index
            write_case(entries, f"{stage}Dense{index:02}", random_data(n,k,seed), stage, "Dense",
                       f"random.Random({seed})", dense_target(n,k), "random_threshold")
    for i, (n, k) in enumerate([(10, 5), (18, 8), (31, 12), (66, 12)]):
        seed = 91938210+i
        write_case(entries, f"small{i}", random_data(n, k, seed), "small", "Dense", f"random.Random({seed})")
    (HERE / "manifest.json").write_text(json.dumps(entries, indent=2) + "\n")

if __name__ == "__main__":
    main()
