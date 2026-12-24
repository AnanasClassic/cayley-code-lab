"""Independent exact proof of all distances by two inclusive weight balls.

Slurm is optional. Locally run python3 directcert.py run build/independent out.csv
The original check matrix is regenerated for each instance. No search policies,
recognition algorithms or original search results except one word are used.
"""
import csv,itertools,json,math,os,subprocess,sys
from pathlib import Path
from collections import Counter
import packholdplan as pl
def read(p):
    with open(p)as f:return list(csv.DictReader(f))
def cases():
    H=list(pl.generate())
    assert H==json.load(open('packhold.json'))and len(H)==288
    orig=read('tables/packhold-bounds.csv');extra=read('tables/tier-ref.csv')
    B={v['name']:v for v in orig};J={v['name']:v for v in extra}
    assert len(B)==len(orig)==len(H) and len(J)==len(extra)==27
    assert set(J)=={k for k in B if B[k]['exact']=='0'}
    for z in H:
        r=B[z['id']];q=J.get(z['id'],r)
        S=[int(e)-1 for e in q['support'].split()]
        assert int(r['lower'])<=len(S)<=int(r['upper'])
        assert len(S)==int(q['lower'])==int(q.get('weight',q.get('upper')))
        yield z,S
def prepare(z,S):
    n,H,blocks=pl.make(z);d=len(S)
    assert d==len(set(S))and 0<=min(S)<=max(S)<n and n==z['n']
    assert all(not sum(r>>j & 1 for j in S)%2 for r in H)
    def take(A,x):
        while x:
            t=x.bit_length()-1
            if t not in A:A[t]=x;return True
            x^=A[t]
        return False
    R={}
    for h in H:take(R,h)
    assert len(R)==z['r']
    # Select a complete basis by augmenting verified disjoint local equations.
    L={};left=set(range(n))
    for group in blocks:
        assert len(group)==len(set(group))and left.issuperset(group)
        left.difference_update(group)
        a=sum(1<<j for j in group)
        assert not take(R,a) and take(L,a)
    tail=[h for h in H if take(L,h)]
    assert len(tail)==len(R)-len(blocks)<63 and len(L)==len(R)
    C=[sum(((r>>j)&1)<<i for i,r in enumerate(tail))for j in range(n)]
    D=d-1;a=D//2
    if not D%2 and a%2:a-=1
    b=D-a
    assert a>=0 and a//2+b//2==D//2
    # A word of weight <=D is made of pairs in each group and singletons.
    # Split the pairs first. Free positions can fill all leftover capacity.
    ways=[math.comb(len(left),q)for q in range(b+1)]
    for g in blocks:
        m=len(g)
        ways=[sum(math.comb(m,s)*ways[j-s]for s in range(0,min(m,j)+1,2))
               for j in range(b+1)]
    stored=sum(ways[:a+1])
    I=[len(blocks),len(left),a,b,stored]
    for g in blocks:
        I+=[len(g),*[C[i]for i in g]]
    I.extend(C[i]for i in sorted(left));I.extend(ways)
    info=dict(name=z['id'],family=z['family'],n=n,k=z['k'],d=d,a=a,b=b,groups=len(blocks),
              residual=len(tail),generated=sum(ways),stored=stored,support=' '.join(str(x+1)for x in sorted(S)))
    return info,' '.join(map(str,I))+'\n'
def tasks():
    return sorted([prepare(*c)for c in cases()],key=lambda x:-x[0]['generated'])
def partition(items,ranks):
    sums=[0]*ranks;parts=[[]for _ in sums]
    for a in items:
        j=min(range(ranks),key=lambda j:sums[j])
        sums[j]+=a[0]['generated']
        parts[j].append(a)
    return parts
def write(dst,rows):
    with open(dst,'w',newline='')as f:
        w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
def run(exe,dst,rank=0,ranks=1):
    rows=[]
    for p,s in partition(tasks(),ranks)[rank]:
        x=subprocess.run([exe],input=s,text=True,capture_output=True)
        if x.returncode:raise ValueError((p['name'],x.stderr))
        gen,sto,probe=map(int,x.stdout.strip().split())
        assert (gen,sto)==(p['generated'],p['stored']) and probe>=0
        rows.append(dict(**p,probes=probe))
        print(rank,len(rows),p['name'],p['d'],gen,sto,probe,flush=True)
    write(dst,sorted(rows,key=lambda x:x['name']))
def collect(dst,*sources):
    rows=[v for s in sources for v in read(s)]
    D={x['name']:x for x in rows}
    assert len(D)==len(rows)==288
    for p,s in tasks():
        x=D[p['name']]
        assert all(str(t)==x[k]for k,t in p.items()) and int(x['probes'])>=0
    write(dst,[D[k]for k in sorted(D)])
    print('independent verified',len(rows),'total',sum(int(v['generated'])for v in rows),
          'peak',max(int(v['stored'])for v in rows),sorted(Counter(int(v['d'])for v in rows).items()))
def slurm():
    i=int(os.environ['SLURM_PROCID']);t=int(os.environ['SLURM_NTASKS'])
    run(str(Path(os.environ['BINDIR'])/'independent'),f'results/directcert/{i}.csv',i,t)
if __name__=='__main__':
    assert __debug__
    if sys.argv[1]=='plan':
        a=tasks()
        print(len(a),sum(p['generated']for p,s in a),max(p['stored']for p,s in a),
              [sum(p['generated']for p,s in u)for u in partition(a,6)])
    elif sys.argv[1]=='slurm':slurm()
    elif sys.argv[1]=='run':run(*sys.argv[2:])
    elif sys.argv[1]=='collect':collect(*sys.argv[2:])
    else:raise ValueError(sys.argv[1])
