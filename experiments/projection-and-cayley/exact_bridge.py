"""Small exact checks for the anchored Cayley graph. CPU, CayleyPy c3a7fbee."""
import csv
from collections import deque, Counter
from pathlib import Path
import torch
from cayleypy import CayleyGraphDef, CayleyGraph, Predictor
from cayleypy.algo import BeamSearchAlgorithm

ROOT = Path(__file__).resolve().parent
KNOWN = dict(CT_9=3, CT_16=5, CT_20=9, CT_23=9, CT_25=5, AJ_04=4)


def reduce_checks(rows, n):
    # Keep original coordinate labels throughout elimination.
    rows = rows.copy()
    pivots = []
    for j in range(n):
        pos = len(pivots)
        pivot = next((i for i in range(pos, len(rows)) if rows[i] >> j & 1), None)
        if pivot is None:
            continue
        rows[pos], rows[pivot] = rows[pivot], rows[pos]
        for i in range(len(rows)):
            if i != pos and rows[i] >> j & 1:
                rows[i] ^= rows[pos]
        pivots.append(j)
    cols = [sum(((row >> j) & 1) << i for i, row in enumerate(rows)) for j in range(n)]
    return cols, [j for j in range(n) if j not in pivots], len(pivots)


def distances(moves, size):
    dist = [-1] * size
    dist[0] = 0
    queue = deque([0])
    while queue:
        s = queue.popleft()
        for h in moves:
            if dist[s ^ h] < 0:
                dist[s ^ h] = dist[s] + 1
                queue.append(s ^ h)
    return torch.tensor(dist)


def values(cols, free, anchor, rank):
    # A direct finish costs popcount. Relax only free moves, since all pivot
    # moves commute with them and can be postponed to the end of the path.
    states = torch.arange(1 << rank)
    exact = distances([h for i,h in enumerate(cols) if i != anchor], len(states))
    current = torch.tensor([i.bit_count() for i in range(len(states))])
    tables = {'B0': current, 'exact': exact}
    for depth in range(1, max(2, len(free)-1)+1):
        previous = current
        for i in free:
            if i != anchor:
                current = torch.minimum(current, 1 + previous[states ^ cols[i]])
        assert torch.all((exact <= current) & (current <= previous))
        if depth <= 2:
            tables[f'B{depth}'] = current
    assert torch.equal(current, exact)
    return tables


def encode(s, rank):
    return [v for i in range(rank) for v in ((s >> i) & 1, 1-((s >> i) & 1))]


def evaluate(name):
    lines = (ROOT/'inputs'/f'{name}.txt').read_text().splitlines()
    n = len(lines[0])
    rows = [int(line[::-1], 2) for line in lines]
    cols, free, rank = reduce_checks(rows,n)
    # Independent exhaustive enumeration of all messages, grouped by anchor.
    best = {a:n+1 for a in free}
    for subset in range(1,1<<len(free)):
        chosen = [a for j,a in enumerate(free) if subset >> j & 1]
        z = 0
        for i in chosen:
            z ^= cols[i]
        for a in chosen:
            best[a] = min(best[a],len(chosen)+z.bit_count())
    assert min(best.values()) == KNOWN[name]
    powers = 2 ** torch.arange(rank)
    for a in free:
        moves = [i for i in range(n) if i != a]
        tables = values(cols,free,a,rank)
        assert 1 + int(tables['exact'][cols[a]]) == best[a]
        permutations = [[j ^ ((cols[i] >> (j//2)) & 1) for j in range(2*rank)] for i in moves]
        definition = CayleyGraphDef.create(permutations,central_state=encode(0,rank),name=f'{name}-{a}')
        graph = CayleyGraph(definition,device='cpu',random_seed=2741,bit_encoding_width=None)
        start = encode(cols[a],rank)
        expected = torch.tensor([encode(cols[a]^cols[i],rank) for i in moves])
        assert torch.equal(graph.get_neighbors_decoded(torch.tensor([start])), expected)
        algorithm = BeamSearchAlgorithm(graph)
        for width in (1,32):
            for method,table in tables.items():
                def score(x):
                    return table[x[:,::2].long() @ powers].float()
                result = algorithm.search(start_state=start,predictor=Predictor(graph,score),
                                          beam_width=width,max_steps=rank,return_path=True)
                weight = None
                support = ''
                if result.path is not None:
                    word = 1 << a
                    for action in result.path:
                        word ^= 1 << moves[action]
                    assert word >> a & 1 and all((word & h).bit_count()%2==0 for h in rows)
                    weight = word.bit_count()
                    assert weight >= best[a]
                    support = ' '.join(str(i+1) for i in range(n) if word >> i & 1)
                if method=='exact':
                    assert weight==best[a]
                yield dict(code=name,rank=rank,anchor=a+1,width=width,score=method,
                           target=best[a],weight=weight,hit=int(weight==best[a]),support=support)


if __name__=='__main__':
    torch.set_num_threads(1)
    torch.manual_seed(2741)
    rows=[]
    for name in KNOWN:
        rows.extend(evaluate(name))
    with (ROOT/'results.csv').open('w',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=rows[0])
        writer.writeheader()
        writer.writerows(rows)
    print(len(rows),Counter((r['width'],r['score']) for r in rows if r['hit']))
