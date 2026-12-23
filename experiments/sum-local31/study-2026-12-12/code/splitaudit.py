"""Reproduce the deterministic block-splitting certificates, standard library only."""
import argparse,csv,subprocess,tempfile,hashlib,random,math,sys,os
from pathlib import Path
from itertools import combinations,product
SIZES=[(7,70),(7,84),(8,80),(8,96),(9,81),(9,99),(10,80),(10,100)]
def examples():
    # Fixed schedule, two draws at each size. Keep every generated code.
    for j,(p,B)in enumerate(SIZES):
        for i in range(2):
            seed=4379100+j*100+i
            rng=random.Random(seed)
            yield f'p{p}b{B}s{i}',p,B,seed,[rng.getrandbits(B) for _ in range((p-1)*B)]
def description(p,B,L):
    return f'{p} {B}\n'+''.join(f'{v%(1<<64)} {v>>64}\n' for v in L)
def ones(x):
    while x:
        i=x&-x;yield i.bit_length()-1;x^=i
def sites(p,B,L):
    """Output positions, as linear forms on the independent heavy bits."""
    u=1<<(p-1)
    for t in range(B):
        off=(p-1)*t
        for c in range(1,u):yield c<<off
        col=sum((v>>t&1)<<j for j,v in enumerate(L))
        yield col
        yield col^(1<<off)
def rank(rows):
    a={}
    for z in rows:
        while z:
            i=z.bit_length()-1
            if i not in a:
                a[i]=z
                break
            z^=a[i]
    return len(a)
def whole_basis(p,B,seed,L,G):
    """Return one verified set of unmeasured blocks. All indices here are zero based."""
    d=p-1;q=1<<d;rng=random.Random(3013113+seed)
    for _ in range(1000):
        free=set(rng.sample(range(B),B//p))
        keep=sorted(set(range(B))-free)
        mask=sum(1<<j for j in keep)
        rows=(L[i*d+j]&mask for i in free for j in range(d))
        if rank(rows)!=len(keep):continue
        columns=[G[i*(q+1)+v-1]for i in keep for v in [*(1<<j for j in range(d)),q]]
        assert len(columns)==rank(columns)==d*B
        return sorted(free)
    raise ValueError('No whole basis found')
def checks(p,B,L):
    """Yield the actual H as parity constraints. Coordinates start from zero."""
    d=p-1;q=1<<d;row=q+1
    inp=[(j//d)*row+(1<<(j%d))-1 for j in range(len(L))]
    for t in range(B):
        off=t*row
        for c in range(1,q):
            if c&(c-1):yield [off+c-1]+[off+(1<<j)-1 for j in ones(c)]
        yield [off+q-1]+[inp[j]for j,w in enumerate(L) if w>>t&1]
        yield [off+q,off+q-1,off]
def emit(prefix,p,B,L,T):
    h=Path(str(prefix)+'.mtx')
    nz=sum(map(len,checks(p,B,L)));n=B*((1<<(p-1))+1);k=B*(p-1)
    with h.open('x')as f:
        f.write('%%MatrixMarket matrix coordinate integer general\n')
        f.write(f'{n-k} {n} {nz}\n')
        for r,v in enumerate(checks(p,B,L),1):
            for i in sorted(v):f.write(f'{r} {i+1} 1\n')
    s=Path(str(prefix)+'.support')
    with s.open('x')as f:f.write(' '.join(str(i+1)for i in T)+'\n')
    # Read the emitted files rather than reusing the generator.
    Y={int(z)for z in s.read_text().split()};assert Y=={i+1 for i in T}
    with h.open()as f:
        assert f.readline().strip()=='%%MatrixMarket matrix coordinate integer general'
        assert list(map(int,f.readline().split()))==[n-k,n,nz]
        parity=[0]*(n-k);total=0
        for line in f:
            i,j,v=map(int,line.split());assert v==1 and 1<=i<=n-k and 1<=j<=n
            parity[i-1]^=int(j in Y);total+=1
        assert total==nz and not any(parity)
def decode(p,B,line):
    a=[int(v)for v in line.split()];assert a[:2]==[p,B]and len(a)==20
    keys=['count','active','weight','multiplicity','x','y']
    return [dict(zip(keys,a[j:j+6]))for j in (2,8,14)]
def support(p,B,L,indices):
    q=1<<(p-1);m=0
    for z in indices:
        i,u=divmod(z,q)
        if z:
            assert 0<=i<B and u
            m^=u<<(i*(p-1))
    return [i for i,x in enumerate(sites(p,B,L))if (m&x).bit_count()%2]
def oracle(p,B,L,out):
    d=p-1;q=1<<d
    cases=[[i*q+(1<<j)]for i in range(B)for j in range(d)]
    all1=[[i*q+a]for i in range(B)for a in range(1,q)]
    all2=[[i*q+a,j*q+b]for j,i in combinations(range(B),2)for a,b in product(range(1,q),repeat=2)]
    for records,test in zip((cases,all1,all2),out):
        T=[support(p,B,L,a)for a in records]
        best=min(map(len,T));active=min(len({x//(q+1)for x in t})for t in T)
        assert len(T)==test['count'] and active==test['active'] and best==test['weight']
        assert sum(len(t)==best for t in T)==test['multiplicity']
        assert len(support(p,B,L,[test['x'],test['y']]))==best
    return sum(len(t)for t in (cases,all1,all2))
def check(name,p,B,seed,L,out,prefix=None):
    k=B*(p-1);q=1<<(p-1);m=q//2;n=B*(q+1)
    assert B%p==0 and len(L)==k
    basis,one,two=out
    assert (basis['count'],one['count'],two['count'])==(k,B*(q-1),math.comb(B,2)*(q-1)**2)
    assert basis['weight']>=one['weight']>=m and two['weight']>=2*m
    G=list(sites(p,B,L))
    assert len(set(G))==len(G)==n and 0 not in G
    unmeasured=whole_basis(p,B,seed,L,G)
    # In H each row has one distinct non-systematic leading position.
    # All other positions occur among earlier coordinates or systematic columns.
    def key(a):return a[0]
    syspos={t*(q+1)+(1<<j)-1 for t in range(B)for j in range(p-1)}
    assert len(syspos)==k and [G[j]for j in sorted(syspos)]==[1<<i for i in range(k)]
    piv=set()
    for row in checks(p,B,L):
        y=0
        assert row[0]not in syspos and row[0]not in piv
        assert all(j in syspos or j in piv for j in row[1:])
        piv.add(row[0])
        for j in row:y^=G[j]
        assert not y
    assert len(piv)==n-k
    D=min(one['weight'],two['weight']);limit=min(one['active'],two['active'])
    T=[]
    for rec in (basis,one,two):
        S=support(p,B,L,[rec['x'],rec['y']]);assert len(S)==rec['weight']
        U=set(S);assert all(not sum(i in U for i in l)%2 for l in checks(p,B,L))
        if len(S)==D:T=S
    if prefix:emit(prefix,p,B,L,T)
    data=dict(id=name,p=p,B=B,seed=seed,n=n,k=k,inner=q+1,unit=basis['weight'],one=one['weight'],two=two['weight'],
        d=D if D<3*m else '',count=sum(v['multiplicity']for v in (one,two)if v['weight']==D)if D<3*m else '',
        single_active=one['active'],pair_active=two['active'],least_active=limit,
        free=B//p,allowed=limit-1-B//p,lower=3*m,swept=one['count']+two['count'],
        sha256=hashlib.sha256(description(p,B,L).encode()).hexdigest(),
        unmeasured=' '.join(str(i+1)for i in unmeasured),
        witness=' '.join(str(i+1)for i in T))
    return data
def run(exe,csvfile=None,selected=None,prefix=None):
    rng=random.Random(3013112)
    small=[(p,B,[rng.getrandbits(B)for j in range(B*(p-1))])for p in range(3,6)for B in (2,3,5)]
    tests=[e for e in examples()if not selected or e[0]==selected]
    assert tests and (not prefix or selected)
    raw=''.join(description(*case)for case in small)+''.join(description(p,B,L)for name,p,B,seed,L in tests)
    txt=subprocess.check_output([exe],input=raw,text=True).splitlines()
    assert len(txt)==len(tests)+len(small)
    checked=sum(oracle(p,B,L,decode(p,B,l))for (p,B,L),l in zip(small,txt))
    print('Independent exhaustive comparisons',checked)
    rows=[]
    for (name,p,B,seed,L),line in zip(tests,txt[len(small):]):
        r=check(name,p,B,seed,L,decode(p,B,line),prefix)
        print(*[r[t]for t in ('id','n','k','unit','one','two','d','count','least_active','allowed','lower','swept')],flush=True)
        rows.append(r)
    if csvfile:
        with csvfile.open('w',newline='')as f:
            w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
    print(sum(r['swept']for r in rows),'nonzero messages on one and two heavy blocks')
    return rows
if __name__=='__main__':
    a=argparse.ArgumentParser(description=__doc__);a.add_argument('--exe',type=Path);a.add_argument('--csv',type=Path)
    a.add_argument('--case');a.add_argument('--export',type=Path)
    q=a.parse_args()
    if q.exe:run(q.exe.resolve(),q.csv,q.case,q.export)
    else:
        with tempfile.TemporaryDirectory()as d:
            exe=Path(d)/'check'
            subprocess.run([os.environ.get('CXX','c++'),'-O3','-std=c++17','-o',exe,'splitcert.cpp'],check=True)
            run(exe,q.csv,q.case,q.export)
