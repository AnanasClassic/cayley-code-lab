"""Minimum distance by two generator bases and local weight tables.

All conclusions, including lower bounds, are checked from the input code.
The algorithm accepts binary parity checks, with no supplied group labels.
"""
from pathlib import Path
from collections import Counter
import argparse, sys, json, time, itertools
import flatdistance as f

class Union:
    def __init__(self,n):
        self.parent=list(range(n));self.size=[1]*n
    def find(self,i):
        p=self.parent
        while p[i]!=i:
            p[i]=p[p[i]];i=p[i]
        return i
    def join(self,i,j):
        i=self.find(i);j=self.find(j)
        if i!=j:
            if self.size[i]<self.size[j]:i,j=j,i
            self.parent[j]=i;self.size[i]+=self.size[j]
    def groups(self):
        parts={}
        for i in range(len(self.parent)):
            if self.size[self.find(i)]>1:parts.setdefault(self.find(i),[]).append(i)
        return list(parts.values())

def sweep(G,order,P):
    """Fundamental circuits supported on at most P pivot positions."""
    basis=f.Span();piv=[]
    edges=[];large=0
    for i in order:
        add,z=basis.add(G[i])
        if add:piv.append(i)
        elif z:
            if z.bit_count()>P:large+=1
            else:edges.append([i]+[piv[j]for j in f.ones(z)])
    return piv,edges,large

def local_basis(G,idx):
    base=f.Span()
    for j in idx:base.add(G[j])
    return base

def recover(G,P=18,*,only_first=False,extension=0,order=None,second_seed=None):
    """Keep the first short circuits. In pass two prioritize small components."""
    n=len(G)
    if order is None:order=range(n)
    merged=Union(n)
    first=[]
    def visit(ids):
        piv,circuits,large=sweep(G,ids,P)
        for a in circuits:
            for j in a[1:]:merged.join(a[0],j)
        first.append((len(circuits),large))
        return piv
    piv=visit(order)
    origin=merged.groups()
    rank=Counter(merged.find(i)for i in piv)
    sizes=[(rank[merged.find(a[0])],a)for a in origin]
    byid=[0]*n
    for r,a in sizes:
        for i in a:byid[i]=r
    if not only_first:
        second=sorted(order,key=byid.__getitem__)
        if second_seed is not None:
            import random
            second=list(order);random.Random(second_seed).shuffle(second)
        visit(second)
    if extension:
        # Put one, or a bucket of components, at the end of one extra order.
        # The union operation never assumes these components are correct.
        cnt=min(len(origin),extension)
        for i in range(cnt):
            omitted=set(itertools.chain.from_iterable(origin[i::cnt]))
            visit(sorted(order,key=omitted.__contains__))
    parts=merged.groups()
    # Pure dependencies among extra columns may form small components.
    # Remove them only when the largest components already give a direct sum.
    if parts:
        rs=[len(local_basis(G,a).basis)for a in parts]
        top=max(rs)
        if min(rs)<top and rs.count(top)*top==len(piv):
            high=[a for r,a in zip(rs,parts)if r==top]
            if len(local_basis(G,itertools.chain.from_iterable(high)).basis)==len(piv):
                parts=high
    return parts,dict(first=len(sizes),components=len(parts),
                      initial_ranks=dict(sorted(Counter(r for r,a in sizes).items())),
                      passes=first)

def terms(G,k,components,maxrank):
    """Create independent local bases, relation bits, tail masks, and global readings."""
    n=len(G);taken=bytearray(n)
    A=f.Span();groups=[];links=[];dropped=0
    def take(part,local):
        base=[]
        for c in local.basis:
            add,m=A.add(c)
            if add:base.append(m)
            else:links.append(m);base.append(-len(links))
        for j in part:
            assert not taken[j]and G[j]
            taken[j]=1
        table=Counter(local.coords(G[j])for j in part)
        groups.append((base,list(table.items())))
    for idx in components:
        local=local_basis(G,idx)
        if len(local.basis)>maxrank:
            dropped+=1;continue
        take(idx,local)
    lost=k-len(A.basis)
    # Extend the set of measurements to full rank if necessary.
    if lost:
        for j,c in enumerate(G):
            if taken[j] or not c:continue
            u=c
            while u:
                i=u.bit_length()-1
                if i not in A.piv:break
                u^=A.piv[i][0]
            if u:take([j],local_basis(G,[j]))
            if len(A.basis)==k:break
    assert len(A.basis)==k
    boundary=[0]*k
    for i,z in enumerate(links):
        for j in f.ones(z):boundary[j]|=1<<i
    tail=[i for i,c in enumerate(G)if c and not taken[i]]
    s=len(links)
    for i,j in enumerate(tail):
        for b in f.ones(A.coords(G[j])):boundary[b]|=1<<(s+i)
    ranks=dict(sorted(Counter(len(b)for b,z in groups).items()))
    width=len(local_basis(G,tail).basis)+s
    stats=dict(groups=len(groups),ranks=ranks,dropped=dropped,uncovered_rank=lost,
               tail=len(tail),relations=s,width=width)
    return A,groups,boundary,s,tail,stats

def local_options(base,columns,boundary):
    weights=f.linear_table(columns,len(base))
    keys=f.expand([boundary[c.bit_length()-1]if c>0 else 1<<(-c-1)for c in base])
    best={}
    for i in range(1,len(weights)):
        z=keys[i]
        if z not in best or weights[i]<best[z][0]:best[z]=(weights[i],i)
    ans=[(w,z,f.total_xor(base[j]for j in f.ones(a)if base[j]>0))for z,(w,a)in best.items()]
    ans.sort()
    assert ans[0][0]>0
    return ans,len(weights)-1

def certify(G,k,parts,*,maxrank=18,steps=4000000,max_states=500000,force_dp=False):
    """Exact dynamic program when budgets suffice. Bounds are valid at interruption."""
    A,local,boundary,s,tail,stats=terms(G,k,parts,maxrank)
    mask=(1<<s)-1
    # Initial upper bound, all systematic rows. Also covers unusual cases
    # in which no compatible single active group exists.
    rowweights=[0]*k
    columns=[A.coords(c)for c in G]
    for v in columns:
        for j in f.ones(v):rowweights[j]+=1
    j=min(range(k),key=rowweights.__getitem__)
    best=rowweights[j];witness=1<<j
    stats.update(row_bound=best)
    def consider(v,x,y):
        nonlocal best,witness
        if not x&mask:
            z=v+(x>>s).bit_count()
            if z<best:
                assert y
                best=z;witness=y
    # The cheapest compatible singleton is inspected before the DP.
    floor0=[];pool=[];all_choices=reductions=0;stored=0
    for base,data in local:
        opt,num=local_options(base,data,boundary)
        all_choices+=num;reductions+=len(opt)
        for w,x,y in opt:
            if w>=best:break
            consider(w,x,y)
        floor0.append(opt[0][0])
        if pool is not None:
            # Drop dominated states after the one-group bound, for memory only.
            opt=[z for z in opt if z[0]<best]
            stored+=len(opt)
            if max_states and stored>max_states:pool=None
            else:pool.append(opt)
    floor0.sort()
    lower=min(best,sum(floor0[:2]))if len(local)>1 else best
    ops=peak=0;reason='local bound'
    if force_dp or lower<best:
        if pool is None:reason='local memory limit'
        else:
            # Only configurations that can still improve the incumbent need be kept.
            pool=sorted([u for u in pool if u],key=lambda a:(a[0][0],len(a)))
            dp={};reason='finished'
            for num,choices in enumerate(pool):
                floor=choices[0][0]
                if not force_dp and floor+floor0[0]>=best:break
                prev=sorted((w,x,y)for x,(w,y)in dp.items()if w+floor<best)
                dp={x:(w,y)for w,x,y in prev}
                hit=False
                for a,u,b in choices:
                    if a>=best:break
                    if u not in dp or a<dp[u][0]:dp[u]=(a,b)
                    for w,x,y in prev:
                        cost=w+a
                        if cost>=best:break
                        if steps and ops>=steps:hit=True;reason='transition limit';break
                        ops+=1
                        key=x^u
                        if key not in dp or cost<dp[key][0]:
                            v=b^y
                            consider(cost,key,v)
                            if cost<best:dp[key]=cost,v
                            if max_states and len(dp)>max_states:
                                hit=True;reason='state limit';break
                    if hit:break
                peak=max(peak,len(dp))
                if hit:
                    lower=min(best,max(lower,floor+floor0[0]))
                    break
            if reason=='finished':lower=best
    S=[i+1 for i,c in enumerate(columns)if(c&witness).bit_count()%2]
    if not 1<=lower<=best==len(S):raise ArithmeticError('Certificate inconsistent')
    stats.update(examined=all_choices,representatives=reductions,dp_steps=ops,peak=peak,
                 stopped=reason,lower=lower,weight=best,exact=lower==best,support=S)
    return stats,tail

def solve(n,rows,*,rank=18,maxrank=18,steps=4000000,max_states=500000,only_first=False,extension=0,detail=False,force_dp=False,refine=False,second_seed=None):
    if min(rank,maxrank)<1 or maxrank>24 or min(steps,max_states,extension)<0:
        raise ValueError('Rank out of range or negative budget')
    t0=time.monotonic()
    G,k,peel=f.generator(n,rows)
    if k==0:return dict(n=n,k=0,lower=None,weight=None,support=[],exact=True,stopped='trivial kernel')
    t1=time.monotonic()
    parts,info=recover(G,rank,only_first=only_first,extension=extension,second_seed=second_seed)
    t2=time.monotonic()
    ans,tail=certify(G,k,parts,maxrank=maxrank,steps=steps,max_states=max_states,force_dp=force_dp)
    if refine and not ans['exact']:
        dense,_=f.discover(G,minimum=min(3,maxrank),maximum=min(18,maxrank)) if maxrank>=2 else ([],0)
        if dense:
            ids={v:i for i,(_,a)in enumerate(dense)for v in a}
            new=[[]for a in dense]
            for j,c in enumerate(G):
                if c in ids:new[ids[c]].append(j)
            alt,rest=certify(G,k,new,maxrank=maxrank,steps=steps,max_states=max_states,force_dp=force_dp)
            lower=max(ans['lower'],alt['lower'])
            if alt['weight']<=ans['weight']:ans,tail,parts=alt,rest,new
            ans.update(lower=lower,exact=lower==ans['weight'],refined=True)
            assert lower<=ans['weight']
    S={i-1 for i in ans['support']}
    if any(sum(j in S for j in row)%2 for row in rows):
        raise ArithmeticError('Parity check failed')
    t3=time.monotonic()
    if detail:
        ans['sets']=[[j+1 for j in part]for part in parts]
        ans['remaining']=[i+1 for i in tail]
    ans.update(n=n,k=k,peeled=peel,**info,generator_time=round(t1-t0,6),recovery_time=round(t2-t1,6),
               certificate_time=round(t3-t2,6),seconds=round(t3-t0,6))
    return ans

if __name__=='__main__':
    a=argparse.ArgumentParser(description=__doc__)
    a.add_argument('matrix',type=Path)
    a.add_argument('--second-seed',type=int)
    for name,v in [('rank',18),('maxrank',18),('steps',4000000),('max-states',500000),('extension',0)]:
        a.add_argument('--'+name,type=int,default=v)
    for n in ('only-first','detail','force-dp','refine'):a.add_argument('--'+n,action='store_true')
    opt=vars(a.parse_args());file=opt.pop('matrix')
    t=time.monotonic()
    result=solve(*f.read_checks(file),**opt)
    result['including_read']=round(time.monotonic()-t,6)
    print(json.dumps(result,ensure_ascii=False))

