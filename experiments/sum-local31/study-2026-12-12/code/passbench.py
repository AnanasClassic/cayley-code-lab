from pathlib import Path
import math,csv,sys,json,random,time,hashlib
import twopass as tp
import passcheck as pc
from partialbounds import covering
import flatdistance as f

def cases():
    seed=13995820
    for p,N in ((6,11),(8,24),(10,48),(12,60)):
        for B in (32,60):
            for L in (2,p,2*p):
                for i in range(4):
                    yield seed,p,N,B,L
                    seed+=1
def separation(G,p,B,T,P=18):
    # A cheap sufficient condition is independent restriction to each group
    # of B-max(L,P) consecutive blocks. Otherwise compute by dual counting
    # on p-bit pieces or exact low-dimensional enumeration.
    U=[G[j]for j in sorted(T)]
    t=f.Span()
    for v in U:t.add(v)
    L=len(t.basis)
    if L!=len(T):return L,0,False
    # Forbid a nonzero combination vanishing in all but max(L,P) blocks.
    h=B-max(P,L)
    if h<=0:return L,0,False
    # Partition into consecutive subgroups and use sum of local distances.
    # Enumerating choices of h misses in a carefully chosen small collection
    # of blocks gives a rigorous bound via puncturing the remaining positions.
    mask=(1<<p)-1
    def independent(ids):
        a=f.Span()
        for v in U:a.add(sum(((v>>(p*i))&mask)<<(j*p)for j,i in enumerate(ids)))
        return len(a.basis)==L
    import itertools
    # Each small group of cells supplies a separate lower bound. If every
    # pair / triple / quadruple restriction is full rank at most r-1 vanish.
    def local_D(ids):
        for r in range((L+p-1)//p,len(ids)+1):
            if all(independent(J)for J in itertools.combinations(ids,r)):return len(ids)+1-r
        return 0
    for g in (4,6,8,10):
        D=sum(local_D(list(range(i,min(i+g,B))))for i in range(0,B,g))
        if D>max(P,L):return L,D,True
    # For the rare remaining case partition into groups, compute the exact
    # distance by Gray-code traversal, using bitwise folding within blocks.
    lo=B
    z=0
    unit=sum(1<<(p*i)for i in range(B))
    for j in range(1,1<<L):
        z^=U[(j&-j).bit_length()-1]
        a=z;m=1
        while 2*m<=p:
            a|=a>>m;m*=2
        if m<p:a|=a>>(p-m)
        lo=min(lo,(a&unit).bit_count())
    assert lo>=D
    return L,lo,lo>max(P,L)

def run_one(case):
    seed,p,N,B,L=case
    G,H,E,T=pc.instance([p]*B,N,L,seed,rule='uniform',tail='dense',placement='shuffle')
    n=len(G);k=p*B
    assert n==B*N+L
    blob=hashlib.sha256(json.dumps(H,separators=(',',':')).encode()).hexdigest()
    tests={'first':dict(only_first=True),'random':dict(second_seed=seed+387510),'guided':{}}
    names=list(tests.keys());random.Random(seed+1195).shuffle(names)
    data={};dur={}
    for name in names:
        z=tp.solve(n,H,rank=18,maxrank=18,steps=400000,max_states=300000,detail=True,**tests[name])
        dur[name]=z['seconds']
        assert z['k']==k and z['lower']<=z['weight']==len(set(z['support']))
        assert len(z['passes'])==(1 if name=='first'else 2)
        S={i-1 for i in z['support']}
        assert min(S)>=0 and max(S)<n and not any(sum(i in S for i in h)%2 for h in H)
        match=pc.letters(z['sets'])==E and set(i-1 for i in z['remaining'])==T
        data[name]=dict(method=name,recovered=int(match),**{u:z[u]for u in (
            'first','components','width','relations','uncovered_rank','tail','examined','representatives',
            'dp_steps','peak','stopped','row_bound','weight','lower')},exact=int(z['exact']),
            support=' '.join(map(str,z['support'])))
    lo=max(x['lower']for x in data.values());hi=min(x['weight']for x in data.values())
    assert lo<=hi
    rank,delta,promise=separation(G,p,B,T)
    if promise:assert data['guided']['recovered']
    info=dict(seed=seed,p=p,N=N,B=B,L=L,k=k,n=n,tailrank=rank,delta_lb=delta,promise=int(promise),
              distance=lo if lo==hi else '',V=covering(n,k,lo)['bound']if lo==hi else '',matrix_sha256=blob)
    return [dict(**info,**data[name])for name in tests],dur

def file(path,rows):
    with open(path,'w',newline='')as f0:
        w=csv.DictWriter(f0,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
def analyze(rows):
    by={(int(v['seed']),v['method']):v for v in rows}
    keys=[x[0]for x in cases()]
    assert len(by)==len(rows)==len(keys)*3
    for a in ('promise','distance'):
        print(a,sum(bool(int(by[s,'guided'][a]or 0))for s in keys))
    for m in ('first','random','guided'):
        D=[by[s,m]for s in keys]
        print(m,*[sum(int(v[k])for v in D)for k in ('recovered','exact','examined','dp_steps')])
    raw={}
    for k in ('recovered','exact'):
        e=[int(by[s,'guided'][k])-int(by[s,'random'][k])for s in keys]
        a=e.count(1);b=e.count(-1);n=a+b
        prob=min(1.,2*sum(math.comb(n,i)for i in range(min(a,b)+1))/(1<<n))
        raw[k]=prob
        print(k,a,b,prob)
    last=0.
    for i,k in enumerate(sorted(raw,key=raw.get)):
        last=max(last,min(1.,(2-i)*raw[k]));print('adjusted',k,last)
def run(prefix=None,trace=None):
    rows=[];times=[]
    for i,case in enumerate(cases()):
        block,dur=run_one(case)
        rows+=block;times.append(dict(seed=case[0],**dur))
        if i%4==3:
            print(i+1,case,[(x['method'],x['recovered'],x['exact'],x['weight'])for x in block],flush=True)
            if prefix:file(prefix,rows)
            if trace:file(trace,times)
    analyze(rows)
if __name__=='__main__':run(*sys.argv[1:])

