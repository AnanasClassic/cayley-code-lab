"""Audit and analyze frozen broad blind tests. Matrix-level paired inference."""
from pathlib import Path
import gzip,sys,os,json,hashlib,csv,collections,statistics
import numpy as np
from prepare import digest,canonical
from stats import META,weight,verify
from analysis import write
from divpanel import optimum
def load(label):
    dest=Path('results',label);p=json.loads((dest/'plan.json').read_bytes())
    a=json.load(open(label+'.json'));meta={x['id']:x for x in a};META.update(meta)
    assert len(a)==len(meta)==len({x['rref_sha256']for x in a})
    for name,x in meta.items():
        raw=Path('inputs',name+'.txt').read_bytes()
        assert digest(raw)==x['sha256'] and canonical(raw)==(x['n'],x['r'],x['rref_sha256'])
    files=list(dest.glob('*.json.gz'));cap=p['seconds']
    assert len(files)==len(p['groups'])
    methods=sorted(p['groups'][0][2]);seeds=sorted({g[1]for g in p['groups']})
    rows=[];seen=set();place={};sha=collections.defaultdict(set);count=0
    parent_coords={}
    # In a repetition extension the family names the *parent* code.
    # Verify parity in its distinct coordinates, and Hx in all coordinates.
    for name,a in meta.items():
        if a['family'] in ('self-dual','even','selforth') and a['params'].get('original') and a['params'].get('added'):
            import coveraudit
            n,_,g,c=coveraudit.gen(Path('inputs',name+'.txt').read_bytes())
            rep={v:i+1 for i,v in enumerate(c) if v}
            assert len(rep)==a['params']['original'] and 0 not in c
            parent_coords[name]=set(rep.values())
            assert all(sum((u>>(i-1))&1 for i in rep.values())%2==0 for u in g)
    for j,(name,seed,order) in enumerate(p['groups']):
        z=json.loads(gzip.decompress((dest/f'{j:05d}.json.gz').read_bytes()))
        assert (z['name'],z['seed'])==(name,seed) and name in meta
        assert order==[r['method'] for r in z['rows']] and sorted(order)==methods
        assert (name,seed) not in seen;seen.add((name,seed))
        assert len(z['cpu'])==1
        k=(z['slurm'],z['rank']);slot=(z['host'],z['cpu'][0]);assert place.setdefault(k,slot)==slot
        for b,u in z['binaries'].items():sha[b].add(u)
        a=meta[name]
        for r in z['rows']:
            verify(name,r['events']);count+=len(r['events'])
            assert r['wall']>0 and (r['wall']>=cap*.97 or optimum(name,r['events'][-1][1]))
            if 'bch_t'in a['params']:assert all(w>=2*a['params']['bch_t']+1 for t,w,s in r['events'])
            if name in parent_coords:
                v=parent_coords[name]
                assert all(len(v.intersection(s))%2==0 for t,w,s in r['events'])
            elif a['family']in ('self-dual','even'):assert all(w%2==0 for t,w,s in r['events'])
            r.update(name=name,seed=seed,job=k[0],cpu=slot[1]);rows.append(r)
    assert len(seen)==len(meta)*len(seeds)
    for job in {j for j,i in place}:
        units=[v for (j,i),v in place.items() if j==job]
        assert len(set(units))==len(units)
    assert all(len(x)==1 for x in sha.values())
    print('verified',label,len(meta),len(rows),count,'valid words',len(place),'workers',sorted(set(z['job']for z in rows)),'missing',sum(weight(r,cap)>meta[r['name']]['n'] for r in rows),flush=True)
    return p,meta,methods,seeds,rows
def ci(X,groups,B,seed=48231354):
    v=np.random.default_rng(seed);s=np.zeros((B,X.shape[1]))
    strata=collections.defaultdict(list)
    for i,h in enumerate(groups):strata[h].append(i)
    for ids in strata.values():
        w=v.multinomial(len(ids),[1/len(ids)]*len(ids),size=B)
        s+=w@X[ids]
    return np.percentile(s/len(X),[2.5,97.5],axis=0)
def sign(x,reps=200000,seed=73125519):
    x=x[np.abs(x)>1e-13]
    v=np.random.default_rng(seed);threshold=abs(x.sum())-1e-10;tail=0
    if len(x)<=19:
        a=np.array([0.])
        for val in x:a=np.r_[a+val,a-val]
        return float(np.mean(np.abs(a)>=threshold))
    for t in range(0,reps,10000):
        w=v.integers(2,size=(min(10000,reps-t),len(x)),dtype=np.int8)
        tail+=int(np.count_nonzero(np.abs(2*(w@x)-x.sum())>=threshold))
    return (tail+1)/(reps+1)
