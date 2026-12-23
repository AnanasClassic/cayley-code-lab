"""Independent exact proof for CHAINHOLD, using a separate inclusive-ball enumerator."""
from pathlib import Path
import math,collections,sys,os,itertools,csv,json,subprocess
import chainholdplan as trial, directcert as reference
def data(row,S):
    info,src=reference.prepare(row,S)
    # The original preparer verifies the witness, ranks and all parity groups
    # independently of the recognition results. For an empty set of groups,
    # balancing the two ball radii needs no evenness restriction.
    if not info['groups']:
        n=row['n'];D=info['d']-1
        a=D//2;b=D-a
        count=[math.comb(n,k)for k in range(b+1)]
        stored=sum(count[:a+1])
        old=list(map(int,src.split()))
        assert old[:2]==[0,n]
        if stored<=90000000:
            info.update(a=a,b=b,generated=sum(count),stored=stored)
            src=' '.join(map(str,[0,n,a,b,stored,*old[5:5+n],*count]))+'\n'
    return info,src
def tasks(preview=False):
    H=list(trial.generate());assert H==json.load(open('chainhold.json'))and len(H)==216
    V={x['id']:x for x in H}
    if preview:
        import gzip
        completed={}
        for p in sorted(Path('results/chainhold').glob('*.json.gz')):
            v=json.load(gzip.open(p));name=v['name']
            if name in completed:continue
            for z in v['rows']:
                if z['exact']:
                    pi=trial.presentation(V[name],v['seed'])[-1]
                    completed[name]=[pi.index(i-1)for i in z['support']]
                    break
    else:
        source=reference.read('tables/chainhold-bounds.csv')
        assert len(source)==216 and {x['name']for x in source}==set(V)
        extra={}
        unknown={x['name']for x in source if int(x['lower'])<int(x['upper'])}
        if unknown:
            extra={r['name']:r for r in reference.read('tables/chainhold-extra.csv')}
            assert set(extra)==unknown
        completed={}
        for q in source:
            x=q['name'];v=extra.get(x,q)
            S=[int(i)-1 for i in v['support'].split()]
            assert int(q['lower'])<=len(S)<=int(q['upper']) and int(v['lower'])==len(S)==int(v['upper'])
            completed[x]=S
    return sorted([data(V[x],S)for x,S in sorted(completed.items())],key=lambda t:-t[0]['generated'])
def partition(items,ranks):
    return reference.partition(items,ranks)
def run(exe,dst,rank=0,ranks=1):
    rows=[]
    for p,s in partition(tasks(),ranks)[rank]:
        assert p['stored']<=90000000
        v=subprocess.run([exe],input=s,text=True,capture_output=True)
        if v.returncode:raise ValueError((p['name'],v.stderr))
        gen,sto,probe=map(int,v.stdout.strip().split())
        assert (gen,sto)==(p['generated'],p['stored']) and probe>=0
        rows.append(dict(**p,probes=probe))
        print(rank,len(rows),p['name'],p['d'],gen,sto,probe,flush=True)
    reference.write(dst,sorted(rows,key=lambda x:x['name']))
def collect(dst,*sources):
    rows=[v for s in sources for v in reference.read(s)]
    D={x['name']:x for x in rows}
    assert len(D)==len(rows)==216
    for p,s in tasks():
        x=D[p['name']]
        assert all(str(t)==x[k]for k,t in p.items()) and int(x['probes'])>=0
    reference.write(dst,[D[k]for k in sorted(D)])
    print('independently verified',len(rows),'total',sum(int(v['generated'])for v in rows),
          'peak',max(int(v['stored'])for v in rows),sorted(collections.Counter(int(v['d'])for v in rows).items()))
def slurm():
    i=int(os.environ['SLURM_PROCID']);t=int(os.environ['SLURM_NTASKS'])
    run(str(Path(os.environ['BINDIR'])/'independent'),f'results/chaincert/{i}.csv',i,t)
if __name__=='__main__':
    assert __debug__
    if sys.argv[1]in ('plan','preview'):
        a=tasks(sys.argv[1]=='preview')
        print(len(a),sum(p['generated']for p,s in a),max(p['stored']for p,s in a),
              [sum(p['generated']for p,s in u)for u in partition(a,12)])
        for p,s in a[:6]:print(p)
    elif sys.argv[1]=='slurm':slurm()
    elif sys.argv[1]=='run':run(*sys.argv[2:])
    elif sys.argv[1]=='collect':collect(*sys.argv[2:])
    else:raise ValueError(sys.argv[1])
