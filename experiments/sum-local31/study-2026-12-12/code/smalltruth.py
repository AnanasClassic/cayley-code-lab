"""Reference is obtained after solver definitions, outside every reported timer."""
import json,sys,subprocess,collections,os,math
from pathlib import Path as P
from prepare import canonical,digest
from web171plan import freeze
from genmatrix import generator,check
def audit(h,raw,v):
    assert digest(raw)==h['sha256']==v['sha'] and canonical(raw)==(h['n'],h['r'],h['rref_sha256'])
    n,k=h['n'],h['k']
    hist={int(j):m for j,m in v['counts'].items()}
    assert max(hist)<=n and min(hist)==0 and hist[0]==1 and min(x for x in hist if x)==v['distance']
    assert v['multiplicity']==hist[v['distance']]
    assert v['tested']==2**k-1 and sum(hist.values())==2**k
    assert (v['n'],v['k'])==(n,k)
    H=[int(x,2)for x in raw.splitlines()]
    for S in v['support']:
        assert 0<min(S) and max(S)<=n and len(S)==len(set(S))==v['distance']
        x=sum(1<<(n-j)for j in S)
        assert not any((x&u).bit_count()%2 for u in H)
    G=generator(raw,h);check(raw,h,G)
    # First two factorial moments from column ranks. Equal nonzero columns
    # always contribute together, distinct nonzero columns are independent.
    C=collections.Counter(tuple(b[j] for b in G)for j in range(n));C.pop(tuple('0'*k),None)
    m=sum(C.values());same=sum(a*(a-1)for a in C.values())
    assert sum(w*a for w,a in hist.items())==m*(1<<(k-1))
    assert sum(w*(w-1)*a for w,a in hist.items())==(m*(m-1)+same)*(1<<(k-2))
    # Every MacWilliams coefficient must be an integer >=0.
    A=[0]*(n+1)
    for w,c in hist.items():
        prev=0;y=1;A[0]+=c
        for j in range(1,n+1):
            t=(n-2*w)*y-(n-j+2)*prev
            assert not t%j
            prev,y=y,t//j
            A[j]+=c*y
    assert min(A)>=0 and not any(y%(1<<k)for y in A)and sum(A)==1<<n
    return True
def run(h,exe,dual=True):
    path=P('inputs',h['id']+'.txt');records=[]
    for args in ([[],['forward']]if dual else [[]]):
        out=subprocess.check_output([exe,path,*args],text=True).splitlines()
        n,k,num,b,m,*s=map(int,out[0].split())
        a=dict(n=n,k=k,tested=num,distance=b,multiplicity=m,counts=dict(tuple(map(int,x.split()))for x in out[1:]),sha=h['sha256'])
        records.append((a,s))
    assert all(v==a for v,s in records)
    a['support']=[s for v,s in records]
    audit(h,path.read_bytes(),a)
    return a
def allvalues(full=True):
    d={}
    for h in json.load(open('smallproof.json')):
        v=P('results/smalltruth',h['id']+'.json')
        if not full and not v.exists():continue
        u=json.load(open(v));assert len(u['support'])==2
        audit(h,P('inputs',h['id']+'.txt').read_bytes(),u)
        d[h['id']]=u['distance']
    return d
if __name__=='__main__':
    H=json.load(open('smallproof.json'));exe=sys.argv[1]
    if exe=='check':
        t=allvalues()
        print('checked',len(t),min(t.values()),max(t.values()),sum(v==1 for v in t.values()))
    elif exe=='test':
        from coveraudit import gen,brute
        for h in [x for x in H if x['k']==18][:3]:
            a=run(h,'build/smalltruth')
            d,v=brute(gen(P('inputs',h['id']+'.txt').read_bytes())[2])
            assert (d,len(v))==(a['distance'],a['multiplicity'])
            print(h['id'],d,len(v))
    else:
        rank=int(os.environ.get('SLURM_PROCID',0));nt=int(os.environ.get('SLURM_NTASKS',1))
        for h in H[rank::nt]:
            path=P('results/smalltruth',h['id']+'.json')
            if not path.exists():freeze(path,run(h,exe))
            else:audit(h,P('inputs',h['id']+'.txt').read_bytes(),json.load(open(path)))
            print('reference',rank,h['id'],h['k'],flush=True)
