from collections import defaultdict,Counter
from pathlib import Path
import json,sys,hashlib
import bpparts as b
from prepare import digest
def assemble(partial):
    root=Path('results/bpparts')
    raw=(root/'plan.json').read_bytes();p=json.loads(raw)
    assert p['source']==digest(Path('ghcheck/benchmarks.zip').read_bytes())
    pieces=defaultdict(list);sizes=Counter();got=0
    for j,(i,x,n,t)in enumerate(p['groups']):
        file=root/f'{j:05d}.json'
        sizes[i]+=n
        if not file.exists() and partial:continue
        v=json.loads(file.read_bytes());got+=1
        assert v['plan']==digest(raw)and v['seed']==p['seed']and (v['name'],v['offset'],v['size'])==(i,x,n)
        assert v['rank']==j%v['tasks'] and len(v['cpu'])==1
        h,_,H=b.q.inputs(i)
        assert h['H_sha256']==v['H']
        assert len(v['events'])==len(v['improved_at'])
        last=h['n']+1
        for z,(u,w,s)in zip(v['improved_at'],v['events']):
            assert x<z<=x+n and 0<u<=v['seconds'] and 0<w<last
            b.q.witness(h,H,s,w);last=w
        pieces[i].append(v)
    assert sizes==Counter({i:10000 for i in b.q.by})
    merged=Path('results/bplinux');merged.mkdir(exist_ok=True)
    total=hits=0
    for i,parts in sorted(pieces.items()):
        if sum(v['size']for v in parts)<10000:
            assert partial
            continue
        r=b.assemble(parts)
        assert r['name']==i
        fn='BP-OSD-'+i+'.json'
        dest=merged/fn;raw=json.dumps(r,separators=(',',':'))+'\n'
        if not dest.exists():dest.write_text(raw)
        assert dest.read_text()==raw
        total+=1
        local=Path('results/ghext',fn)
        if local.exists():
            z=json.load(open(local))
            b.q.verify(z)
            def same(q):return [e[1:]for e in q['events']],q['counts']['improved_at'],q['counts']['hits_first_epoch']
            print(i,'two platforms',same(z)==same(r),z['events'][-1][1],r['events'][-1][1]);hits+=1
    print('merged',total,'H from',got,'pieces','two platforms',hits)
    if not partial:assert total==171 and got==len(p['groups'])
if __name__=='__main__':assemble('--partial'in sys.argv)
