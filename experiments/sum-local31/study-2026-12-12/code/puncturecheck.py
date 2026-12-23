"""Vary the rank loss and puncture the inner codes. No parameters passed to solve."""
from pathlib import Path
import random,csv,json,sys
import flatdistance as f
from flatcheck import scramble
from partialbounds import covering
def construct(p,B,seed):
    rng=random.Random(seed)
    q=1<<(p-1);m=q//2;d=p-1;k=B*d
    assert m>=4*B and B%p==0
    # Uniform full row rank k by rejection. The resulting subspace is uniform.
    while True:
        S=f.Span();V=[rng.getrandbits(k)for _ in range(k+B)]
        for col in V:S.add(col)
        if len(S.basis)==k:break
    pos=[None]*(k+B)
    rows=[];n=0;least=m
    for b in range(B):
        # Positions of the physical core readings, as a basis of V^B.
        pool=[x for x in range(1,q)if x.bit_count()>1]
        drop=set(rng.sample(pool,rng.randint(m//8,m//4)))
        least=min(least,m-len(drop))
        for j in range(d):pos[b*d+j]=n+j
        n+=d
        for a in pool:
            if a not in drop:
                rows.append([n,*[pos[b*d+j]for j in f.ones(a)]])
                n+=1
        pos[k+b]=n;rows.append([n+1,n,pos[b*d]]);n+=2
    # One equation per nonbasis coordinate of the outer code.
    core=f.Span();basis=[]
    for j,c in enumerate(V):
        add,mask=core.add(c)
        if add:basis.append(pos[j])
        else:rows.append([pos[j]]+[basis[i]for i in f.ones(mask)])
        if j==k-1:drop=k-len(basis)
    assert len(basis)==k and len(rows)==n-k
    H,_=scramble(n,rows,seed*799)
    return n,k,drop,H,least
def run(path=None):
    rows=[]
    for p,B in [(7,7),(8,16),(9,27),(10,60),(11,121)]:
        for i in range(4 if p<11 else 2):
            seed=5329600+100*p+i
            n,k,drop,H,u=construct(p,B,seed)
            res=f.solve(n,H)
            assert res['exact']and res['lower']==res['weight']<=2*u
            assert res['k']==k and res['residual']==drop and res['found']==B and res['ranks']=={p-1:B}
            assert res['layers_complete']<=1
            if drop:assert res['weight']<=2*B
            else:assert res['weight']>=u
            row=dict(seed=seed,p=p,B=B,n=n,k=k,missing=drop,d=res['weight'],layers=res['layers_complete'],
                examined=res['examined'],compatible=res['compatible'],**covering(n,k,res['weight']))
            rows.append(row);print(*row.values(),flush=True)
    if path:
        with open(path,'w',newline='')as f0:
            w=csv.DictWriter(f0,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
if __name__=='__main__':run(*sys.argv[1:])

