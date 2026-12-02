from confirmation import form
from report import write
from common import *
import statistics,math
def run():
    primary=[json.loads(l) for l in (ROOT/'results/confirmation.jsonl').read_text().splitlines()]
    ref={(r['seed'],r['a']):r for r in primary if r['method']=='numeric_guard'}
    by={};init={}
    for seed,anchor in ref:
        if seed not in init:init[seed]=form(seed)
    for line in (ROOT/'results/guard_controls.jsonl').read_text().splitlines():
        r=json.loads(line);seed=r['seed'];a=r['a'];key=(seed,a);m=r['method']
        assert key in ref and key not in by.setdefault(m,{})
        h,cols,perm=init[seed]
        if r['word']:
            path=[j+(j>=a) for j in r['path']];assert len(path)==len(set(path))==31 and xor_indices(cols,path)==cols[a]
            w=(1<<perm[a])^sum(1<<perm[j] for j in path)
            assert w.bit_count()==32 and f'{w:050x}'==r['word'] and all((w&v).bit_count()%2==0 for v in h)
        else:assert r['earliest'] is None and r['path'] is None
        if m=='numeric_guard':assert all(r[k]==ref[key][k] for k in ('word','path','earliest'))
        by[m][key]=r
    assert len(ref)==64 and len(by)==3 and all(set(g)==set(ref) for g in by.values())
    rows=[];paired=[]
    for m,g in by.items():
        rows.append(dict(method=m,n=len(g),solved=sum(bool(r['word']) for r in g.values()),
                    hits_30us=sum(bool(r['word']) and r['ns']<=30000 for r in g.values()),
                    training_words=sum(r['seen_training'] for r in g.values()),
                    first_layer=sum(r['earliest']==1 for r in g.values()),
                    second_layer=sum(r['earliest']==2 for r in g.values()),
                    median_ms=round(statistics.median(r['ns'] for r in g.values())/1e6,2)))
        if m=='numeric_guard':continue
        w=sum(bool(by['numeric_guard'][k]['word']) and not g[k]['word'] for k in g)
        l=sum(bool(g[k]['word']) and not by['numeric_guard'][k]['word'] for k in g)
        p=min(1.,2*sum(math.comb(w+l,i) for i in range(min(w,l)+1))/2**(w+l))
        paired.append(dict(control=m,only_network=w,only_control=l,descriptive_mcnemar=round(p,4)))
    write('guard_controls.csv',rows);write('guard_paired.csv',paired)
if __name__=='__main__':run()
