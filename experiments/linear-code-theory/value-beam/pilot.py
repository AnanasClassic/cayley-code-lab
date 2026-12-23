"""Small controlled experiment. Fixed anchor is supplied to all policies."""
from check import *
from math import log2

def unique(A,r,u,w):
    # Every nonempty dependency of size <= 6 is the XOR of two disjoint
    # sets of size <=3 with matching syndromes (including the empty set).
    cols=A+[1<<i for i in range(r)]
    target=u|(syn(A,u)<<len(A))
    assert target.bit_count()==w==6
    seen={0:0};found=False
    for t in (1,2,3):
        for tup in combinations(range(len(cols)),t):
            x=0;s=0
            for i in tup:x|=1<<i;s^=cols[i]
            if s in seen:
                if x^seen[s]!=target:return False
                found=True
            else: seen[s]=x
    assert found
    return True

def cases():
    r=k=28;w=6;m=5
    rng=Random(161230)
    draws=0;good=0
    while good<16:
        draws+=1
        jt=rng.sample(range(k),m);a=jt[0]
        u=sum(1<<j for j in jt)
        A=[rng.getrandbits(r) for i in range(k)]
        A[a]=syn(A,u^(1<<a))^(1<<rng.randrange(r))
        if not unique(A,r,u,w):continue
        good+=1
        yield A,a,u
    print('sampled',draws,'accepted',good)

def run(A,a,u,B,t):
    # Monotone beam. Evaluate B_t at each child with the correct residual mask.
    # Measure ranking and success using the completion actually inspected.
    k=len(A);full=(1<<k)-1
    front={1<<a}
    retained=[];exam=0;at=None;best=k+1;first_rank=None
    for step in range(1,6):
        pool=front if step==1 else {p|(1<<i) for p in front for i in members(full^p)}
        ranked=[]
        for p in pool:
            s=syn(A,p);J=full^p
            val,y=look(A,J,s,t)
            exam+=sum(comb(k-step,z) for z in range(t+1))
            assert not y&p and (p|y).bit_count()+syn(A,p|y).bit_count()==step+val
            best=min(best,step+val)
            if step+val==6 and at is None: at=step
            ranked.append((val,p))
        ranked.sort()
        if step==2:first_rank=next(i+1 for i,(_,p) in enumerate(ranked) if (p&u)==p)
        front={p for v,p in ranked[:B]}
        retained.append(int(any((p&u)==p for p in front)))
    assert all(x>=y for x,y in zip(retained,retained[1:]))
    assert (at is not None)==bool(retained[max(0,5-t-2)])
    return retained,at,best,exam,first_rank

def main():
    dataset=list(cases())
    print('n=56 j=6 m=5 single good anchor per code. Ties by mask.')
    print('beam t retained at depths 1..5, found by completion, average best, terminal tests full, rank1')
    for B in (1,4):
        for t in (0,1,2):
            rows=[run(A,a,u,B,t) for A,a,u in dataset]
            print(B,t,[sum(row[0][i] for row in rows) for i in range(5)],
                  sum(row[1]!=None for row in rows),sum(row[2] for row in rows)/len(rows),
                  sum(row[3] for row in rows),sum(row[4]==1 for row in rows))
    print('Exact V* width 1: every best extension is optimal, so 16/16 by the prefix lemma.')
    # An explicit smaller case with exact uniform MSE where the planted success is destroyed.
    rng=Random(162008)
    for it in range(100):
        k=14;r=k;I=(1<<k)-1
        A=[rng.getrandbits(r) for i in range(k)]
        ws=[(u.bit_count()+syn(A,u).bit_count(),u) for u in range(1,1<<k)]
        w,u=min(ws)
        if sum(v==w for v,x in ws)!=1 or u.bit_count()<3:continue
        a=next(members(u)); J=I^(1<<a)
        V=distances(A,r,J)
        U=V.copy()
        for i in members(u&J):
            s=A[a]^A[i];assert V[s]==w-2
            U[s]=r
        # Each good child has higher score than every bad child under U.
        js=sorted(members(J),key=lambda j:(U[A[a]^A[j]],j))
        if any((u>>j)&1 for j in js[:4]):continue
        print('uniform failure example',it,'A',A,'w',w,'u',u,'a',a)
        print('errors',sum(x!=y for x,y in zip(V,U)),len(V),'MSE',sum((x-y)**2 for x,y in zip(V,U))/len(V))
        print('optimal siblings',list(members(u&J)),'top4',js[:4])
        return
    raise AssertionError('no failure case')
if __name__=='__main__':main()
