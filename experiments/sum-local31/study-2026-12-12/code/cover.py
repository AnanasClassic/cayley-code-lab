"""Independent prefix enumeration for large no-hit searches.
Rebuild all neighborhoods from sets in Python. No pruning by a cost bound
is possible above this frontier, as certified by the depth inequalities.
"""
from pathlib import Path
import json,sys,time,collections
from exact_run import digest

def mix(x):
    mask=2**64-1
    x=x&mask
    x=(x^(x>>30))*0xbf58476d1ce4e5b9&mask
    x=(x^(x>>27))*0x94d049bb133111eb&mask
    return x^(x>>31)
def frontier(file,J,cap,rule,lo,hi,split,total):
    raw=Path(file).read_text().splitlines();z=len(raw)//J;n=len(raw[0])
    assert n%z==0 and split>=2 and total>=2
    assert rule in (3,31,41)
    checks=[sorted(i for i,v in enumerate(l)if v=='1')for l in raw]
    variables=[[c for c,r in enumerate(raw)if r[v]=='1']for v in range(n)]
    assert all(len(q)==J for q in variables)
    for v,a in enumerate(variables):
        assert [c//z for c in a]==list(range(J))
        assert [(c//z)*z+((c+1)%z)for c in a]==variables[(v//z)*z+((v+1)%z)]
    # At t=1 there are J odd checks. Each following bit can add at most J-2.
    # Thus |odd| <= 2+(J-2)t <= cap-t-3 before the split.
    assert 2+(J-2)*(split-1)<=cap-(split-1)-3
    counts=[0]*total;hashes=[0]*total
    by_depth=collections.Counter()
    def descend(depth,key,odd,forbid):
        by_depth[depth]+=1
        if depth==split:
            b=key%total;counts[b]+=1;hashes[b]^=key
            return
        assert odd
        best=None
        for c,slot in odd.items():
            opts=[v for v in checks[c] if v not in forbid]
            if not opts:return
            adj={t for v in opts for t in variables[v] if t in odd}
            score=(16 if rule==3 else 1)*len(opts)-len(adj)+1
            if best is None or (score,slot)<best[:2]:best=(score,slot,opts)
        banned=set(forbid)
        slots=set(odd.values())
        for v in best[2]:
            banned.add(v)
            new=odd.copy();label=0
            for c in variables[v]:
                if c in new:del new[c]
                else:
                    while label in slots:label+=1
                    new[c]=label;label+=1
            descend(depth+1,mix(key+v+1),new,banned)
    for root in range(lo,hi):
        descend(1,mix(root+112),{c:j for j,c in enumerate(variables[z*root])},set(range(root*z+1)))
    return dict(front=sum(counts),prefix_nodes=sum(by_depth.values())-sum(counts),by_depth=dict(by_depth),counts=counts,signatures=hashes)
def audit(label,known=None):
    f=Path('tables',label+'-frontier.json')
    if known is None:
        path=next(Path('results',label).glob('*.json'))
        args=json.loads(path.read_text())['cmd']
        known=args[1:8]+args[9:10]
    file=known[0]
    J,cap,rule,lo,hi,depth,total=map(int,known[1:])
    t=time.monotonic()
    q=frontier(file,J,cap,rule,lo,hi,depth,total)
    f.write_text(json.dumps(dict(**q,sha256=digest(file),args=known),indent=1)+'\n')
    print(label,'independent prefixes',q['front'],'nodes to split',q['prefix_nodes'],round(time.monotonic()-t,3),'s',flush=True)
def verify(label):
    q=json.loads(Path('tables',label+'-frontier.json').read_text())
    known=q['args'];file=known[0]
    assert q['sha256']==digest(file)
    J,cap,rule,lo,hi,depth,total=map(int,known[1:])
    assert lo==0 and hi==len(Path(file).read_text().splitlines()[0])*J//len(Path(file).read_text().splitlines())
    base=Path('results',label)
    paths=sorted(base.glob('*.json'))
    assert len(paths)==total,(len(paths),total)
    nodes=tasks=seconds=0
    sources=set();bins=set();jobs=set();hosts=set()
    for i,path in enumerate(paths):
        assert path.name==f'{i:05}.json'
        row=json.loads(path.read_text());cmd=row['cmd']
        assert row['tag']==label and row['h']==q['sha256']
        assert cmd[1:8]+cmd[9:]==known and int(cmd[8])==i
        s=row['output'].splitlines()
        assert [v.split()[0] for v in s]==['R']*(hi-lo)+['P','EXCLUDED']
        u=[tuple(int(y) for y in x.split(':'))for x in s[-2].split()[1:]]
        assert len(u)==cap and all(0<=j<=v for v,j in u)
        assert [int(r.split()[1])for r in s[:-2]]==list(range(lo,hi))
        a=list(map(int,s[-1].split()[1:-1]))
        assert a[:10]==[cap,lo,hi,rule,depth,i,total,q['front'],q['counts'][i],q['signatures'][i]]
        assert a[10]==sum(v for v,_ in u)==sum(int(r.split()[2])for r in s[:-2])
        assert sum(v for v,_ in u[:depth-1])==q['prefix_nodes'] and u[depth-1][0]==a[8]
        nodes+=a[10];tasks+=a[8];seconds+=row['wall']
        sources.add(row['src']);bins.add(row['binary']);jobs.add(row['job']);hosts.add(row['host'])
    assert tasks==sum(q['counts'])==q['front'] and len(sources)==1
    assert next(iter(sources)) in {digest(s)for s in Path().glob('*.cpp')}
    res=dict(label=label,cutoff=cap,lower=2*(cap//2+1),shards=total,subtrees=tasks,nodes=nodes,unique_tree_nodes=nodes-(total-1)*q['prefix_nodes'],wall_sum=seconds,jobs=sorted(jobs),binaries=sorted(bins),source=sorted(sources),input=q['sha256'],hosts=sorted(hosts))
    Path('tables',label+'-completion.json').write_text(json.dumps(res,indent=2)+'\n')
    print(label,'COMPLETE',cap,'nodes',nodes,'lower',res['lower'],round(seconds/3600,2),'worker-hours')
if __name__=="__main__":
    if sys.argv[1]=='generate':audit(sys.argv[2],sys.argv[3:]or None)
    else:
        for lab in sys.argv[1:]:verify(lab)
