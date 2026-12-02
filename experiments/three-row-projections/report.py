"""Recompute all reported outcomes and independently validate saved words."""
import collections
import functools
import hashlib
import json
import random
import statistics
from pathlib import Path
from inputs import get_input

ROOT=Path(__file__).resolve().parent
R=ROOT/'results'
C=json.loads((ROOT/'protocol.json').read_text())
case=json.loads((ROOT/'case.json').read_text())
matrix=(ROOT/'matrices/QR200.txt').read_bytes()
assert hashlib.sha256(matrix).hexdigest()==case['sha256']
H=[int(row[::-1],2) for row in matrix.decode().splitlines()]
@functools.lru_cache(maxsize=None)
def syndrome(mask):
    return sum(((mask&r).bit_count()%2)<<j for j,r in enumerate(H))
@functools.lru_cache(maxsize=None)
def perm(seed):
    return get_input(case,'permuted',seed)[1]
def witness(w,weight=32):
    v=int(w,16)
    assert v.bit_count()==weight and v and syndrome(v)==0
    return v
def median(v):return statistics.median(v)
def native(filename,setting):
    rows=collections.defaultdict(dict)
    for line in (R/(filename+'.txt')).read_text().splitlines():
        seed,m,w,*times=line.split();seed=int(seed)
        witness(w);times=list(map(int,times));assert len(times)==9 and min(times)>=0
        name=setting['methods'][int(m)]
        assert seed not in rows[name];rows[name][seed]=median(times)
    lo,hi=setting['seeds']
    assert set(rows)==set(setting['methods'])
    assert all(set(values)==set(range(lo,hi+1)) for values in rows.values())
    return {m:{'n':len(v),'hits_us':{d:sum(t<=d*1000 for t in v.values()) for d in [10,30,100]},
               'median_us':median(v.values())/1000} for m,v in rows.items()}
def graph(filename):
    rows=collections.defaultdict(dict)
    for line in (R/(filename+'.jsonl')).read_text().splitlines():
        t=json.loads(line);a=t['anchor'];key=(t['seed'],t.get('query',a));name=t['method']
        assert key not in rows[name]
        if a<0:
            truth=int(t['planted'],16);assert truth.bit_count()==t['budget']<=8
            if t['word']:assert int(t['word'],16)==truth
        elif t['word']:assert witness(t['word'])>>perm(key[0])[a]&1
        rows[name][key]=t
    assert len({tuple(sorted(arm)) for arm in rows.values()})==1
    exp={'anchor':64,'followup_anchor':64,'syndrome':64,'beam_test':128,'beam_replication':256,'diversity_test':256,'mixed_ablation':256}[filename]
    assert all(len(arm)==exp for arm in rows.values())
    metrics={}
    for m,arm in rows.items():
        values=list(arm.values())
        metrics[m]={'hits':sum(bool(v['word']) for v in values),'n':len(values),
                    'median_ms':median(v['ns'] for v in values)/1e6,
                    'mean_checks':statistics.mean(v['checks'] for v in values),
                    'hits_10ms':sum(bool(v['word']) and v['ns']<=10000000 for v in values),
                    'hits_30us':sum(bool(v['word']) and v['ns']<=30000 for v in values)}
    pairs={}
    for m,n in [('mixed','mixed_initial'),('mixed_initial','random'),('mixed','trained'),('mixed','random'),('trained','initial'),('trained','p0'),('trained','random'),('rl','random'),('safe1','fullguard1'),('p1','p0'),('fullguard1','p0')]:
        if m not in rows or n not in rows:continue
        groups=collections.defaultdict(int);diff=[];different_words=0
        for key,x in rows[m].items():
            y=rows[n][key]
            d=int(bool(x['word']))-int(bool(y['word']))
            diff.append(d);groups[key[0]]+=d;different_words+=x['word']!=y['word']
        rng=random.Random(631);sums=list(groups.values())
        draws=sorted(100*sum(rng.choices(sums,k=len(sums)))/len(diff) for _ in range(5000))
        pairs[m+'-'+n]={'won':diff.count(1),'lost':diff.count(-1),'different_words':different_words,
                         'difference_pp':100*sum(diff)/len(diff),'basis_bootstrap_95_pp':[draws[125],draws[4874]]}
    if filename=='followup_anchor':assert pairs['safe1-fullguard1']['different_words']==0
    return {'metrics':metrics,'paired':pairs}
def audit():
    rows=[line.split() for line in (R/'upperbounds.txt').read_text().splitlines()]
    assert len(rows)==len(set(r[0] for r in rows))==128
    for r in rows:
        for i in range(7):witness(r[2+2*i],int(r[1+2*i]))
        assert r[5:7]==r[13:15] and r[16]==r[26]
    return {'best':[{'median_weight':median(int(r[1+2*i]) for r in rows),
                     'hits':sum(int(r[1+2*i])==32 for r in rows)} for i in range(7)],
            'counts':[{'kept':sum(int(r[15+2*q]) for r in rows),'hit':sum(int(r[16+2*q]) for r in rows)} for q in range(6)]}
if __name__=='__main__':
    out={f:graph(f) for f in ['anchor','followup_anchor','syndrome','beam_test','beam_replication','diversity_test','mixed_ablation']}
    out.update(native=native('native',C['native']),followup_native=native('followup_native',C['followup']),audit=audit())
    diag=collections.defaultdict(list)
    for line in (R/'diversity_diagnosis.jsonl').read_text().splitlines():
        r=json.loads(line);diag[('random_only' if r['random_won'] else 'trained_only')+'_'+r['method']].append(r)
    assert sorted(map(len,diag.values()))==[20,20,35,35]
    out['diversity_diagnosis']={group:{'n':len(v),'starts_with_second_layer_finish':sum(bool(x['parents']) for x in v),'mean_parents':statistics.mean(x['parents'] for x in v),'mean_children':statistics.mean(x['children'] for x in v),'mean_pair_distance':statistics.mean(x['mean_pair_distance'] for x in v)} for group,v in diag.items()}
    text=json.dumps(out,indent=2,sort_keys=True)+'\n'
    (R/'summary.json').write_text(text)
    print('Validated all holdout words, starts, paired outcomes and exhaustive triple diagnostic.')
    for f in ['beam_test','beam_replication']:print(f,out[f])
