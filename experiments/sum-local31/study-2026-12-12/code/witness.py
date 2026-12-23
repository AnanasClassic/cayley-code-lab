"""Verify every improvement and compare orbits using two coordinate conventions."""
from pathlib import Path
import json,csv,sys
from collections import Counter
from exact_run import digest
from make_exact import lifted
def check(labels):
    f=Path('qc/K48.txt')
    doc=json.loads(Path('source/kasai.json').read_text())[-1]
    E=doc['E'];z=doc['P'];L=doc['L'];n=z*L
    assert f.read_bytes()==lifted(E,z)
    rows=[int(r[::-1],2) for r in f.read_bytes().splitlines()]
    words={};runs=[]
    def ingest(name,idx,t,w,a):
        assert len(a)==w and w>0 and max(a)<n and min(a)>=0 and len(set(a))==w
        assert all(not (sum(1<<j for j in a)&h).bit_count()%2 for h in rows)
        # Standard array convention is 0-based, tL+b.
        b=tuple(sorted((j%z)*L+j//z for j in a))
        for layer in E:
            synd=Counter((i//L+layer[i%L])%z for i in b)
            assert all(not v%2 for v in synd.values())
        if w>46:return
        orb={tuple(sorted(((i//L+k)%z)*L+i%L for i in b)) for k in range(z)}
        c=min(orb)
        if c not in words:
            words[c]=dict(label=name,index=idx,seconds=t,weight=w,period=len(orb),block1=' '.join(str(i+1) for i in sorted(a)),interleaved0=' '.join(map(str,b)),canonical0=' '.join(map(str,c)),hits=0)
        words[c]['hits']+=1
        return c
    ref=json.loads(Path('source/reference_word.json').read_text())['upper_bound_witness']
    ingest('Kasai',-1,0.,46,[(i%L)*z+i//L for i in ref])
    for label in labels:
        for path in sorted(Path('results',label).glob('*.json')):
            o=json.loads(path.read_text())
            assert o['input']==digest(f)
            sec=float(o['cmd'][-2])
            seen=set()
            for t,w,x in o['events']:
                assert 0<=t<=sec
                key=ingest(label,path.stem,t,w,[i-1 for i in x])
                if key:seen.add(key)
            runs.append(dict(label=label,index=path.stem,method=o['method'],seed=o['seed'],seconds=sec,wall=o['wall'],bases=o['counts'][0],best=min(v[1] for v in o['events']),orbits46_or_less=len(seen)))
    for fn,data in [('K48-words',sorted(words.values(),key=lambda d:d['weight'])),('K48-runs',runs)]:
        with open('tables/'+fn+'.csv','w',newline='') as fp:
            wr=csv.DictWriter(fp,fieldnames=data[0]);wr.writeheader();wr.writerows(data)
    print(len(runs),'runs',sum(u['seconds']for u in runs),'s',Counter(d['weight']for d in words.values()),'orbits including reference',sum(d['period']for d in words.values()),'distinct supports')
if __name__=='__main__':check(sys.argv[1:] or ['k48'])
