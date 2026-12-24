"""Independent tests for the two-basis method, including scrambled parity checks."""
import random,itertools,sys,csv,math
from pathlib import Path
import flatdistance as f
import twopass as tp

def brute(n,H):
    masks=[sum(1<<j for j in w)for w in H]
    allw=[z.bit_count()for z in range(1,1<<n)if all((z&x).bit_count()%2==0 for x in masks)]
    return ((len(allw)+1).bit_length()-1,min(allw,default=None))
def check_tiny():
    rng=random.Random(92136100)
    total=0;cap=0;linked=0;exact=0;nontrivial=0;dp=0;short=0
    for n in range(1,15):
        for j in range(50):
            prob=rng.choice([.08,.22,.33,.5,.75,.9])
            H=[[a for a in range(n)if rng.random()<prob]for i in range(rng.randrange(n+4))]
            k,d=brute(n,H)
            for lim,passes,extend,ref in [(1,False,0,False),(0,True,0,False),(0,False,2,False),(0,False,0,True)]:
                z=tp.solve(n,H,rank=rng.randrange(1,7),maxrank=rng.randrange(1,6),steps=lim,max_states=lim*3,
                    only_first=passes,extension=extend,force_dp=bool(total%2),refine=ref)
                total+=1
                assert z['k']==k
                if k:
                    nontrivial+=1
                    cap+=z['lower']!=z['weight']
                    assert z['lower']<=d<=z['weight'],(n,k,d,H,z)
                    assert z['exact']==(z['lower']==z['weight'])
                    linked+=z['relations']>0
                    exact+=z['exact']
                    if not lim:assert z['exact']
                    short+=z['stopped']=='local bound'
                    dp+=z['dp_steps']>0
                    S={i-1 for i in z['support']}
                    assert S and len(S)==z['weight']and not any(len(S.intersection(v))%2 for v in H)
                else:assert z['weight']is None and z['exact']
    print('tiny',total,'nontrivial',nontrivial,'exact',exact,'censored',cap,'DP work',dp,'linked',linked,'direct',short)

def local(p,N,rng,rule='hub'):
    if rule=='hub':
        assert p+1<=N<1<<p
        selected=[1<<i for i in range(p)]+[(1<<p)-1]
        taken=set(selected)
        while len(selected)<N:
            x=rng.randrange(1,1<<p)
            if x not in taken:selected.append(x);taken.add(x)
        return selected
    if rule=='ring':
        a=[1<<i for i in range(p)]
        a+=[(1<<i)+(1<<(i+1))for i in range(p-1)]
        return a
    if rule=='simplex':return list(range(1,1<<p))
    if rule=='even':return [1<<i for i in range(p)]+[(1<<p)-1]
    if rule=='uniform':
        assert p+1<=N<1<<p
        # Independently sample distinct nonzero columns until rank and
        # connectedness hold. No filtering by weight or distance.
        while True:
            a=rng.sample(range(1,1<<p),N)
            piv,edges,_=tp.sweep(a,range(len(a)),p)
            if len(piv)!=p:continue
            u=tp.Union(len(a))
            for e in edges:
                for i in e[1:]:u.join(e[0],i)
            if len(u.groups())==1 and u.size[u.find(0)]==N:return a
    raise KeyError(rule)

def inject(p,L,rng):
    assert L<=p
    basis=f.Span()
    while len(basis.basis)<L:basis.add(rng.randrange(1,1<<p))
    return basis.basis

def instance(dims,N,L,seed,*,rule='hub',tail='inject',placement='shuffle',rowmix=True):
    rng=random.Random(seed)
    B=len(dims);k=sum(dims)
    # Choose the basis for each block and the global positions.
    A=[];parts=[];top=0;core=[];r0=0;global_cols=[0]*L
    for i,p in enumerate(dims):
        subset=local(p,N if type(N)==int else N[i],rng,rule if type(rule)==str else rule[i])
        parts.append(range(len(A),len(A)+len(subset)))
        idx=f.Span()
        for v in subset:
            if idx.add(v)[0]:core.append(len(A))
            A.append(v<<r0)
        if tail in ('inject','repeat'):added=inject(p,L,rng)
        elif tail=='dense':added=[rng.getrandbits(p)for j in range(L)]
        elif tail=='weak':added=[1 if i<max(dims)else 0]
        elif tail=='identity':added=[1<<j for j in range(L)]
        else:raise KeyError(tail)
        for j,g in enumerate(added):global_cols[j]|=g<<r0
        r0+=p
    assert r0==k and len(core)==k
    if tail=='repeat':global_cols.extend(f.total_xor(global_cols[:a])for a in range(2,L+1))
    T=list(range(len(A),len(A)+len(global_cols)))
    A+=global_cols
    n=len(A)
    if placement=='shuffle':order=list(range(n));rng.shuffle(order)
    elif placement=='first':order=T+list(range(n-len(T)))
    elif placement=='last':order=list(range(n))
    elif placement=='pieces':
        order=T+sorted(core,key=lambda j:rng.random())
        selected=set(order)
        order+=[j for j in range(n)if j not in selected]
    else:raise KeyError(placement)
    P=[None]*n
    for i,j in enumerate(order):P[j]=i
    base=f.Span()
    for j in core:base.add(A[j])
    assert len(base.basis)==k
    chosen=set(core)
    H=[]
    for j in range(n):
        if j in chosen:continue
        H.append([P[j]]+[P[core[a]]for a in f.ones(base.coords(A[j]))])
    if rowmix:
        rng.shuffle(H)
        for _ in range(len(H)//12):
            i,j=rng.sample(range(len(H)),2)
            H[i]=sorted(set(H[i])^set(H[j]))
        H+=[[],*H[:3]]
    expected=frozenset(frozenset(P[j]for j in part)for part in parts)
    return [A[j]for j in order],H,expected,set(P[j]for j in T)

def letters(v):return frozenset(frozenset(z-1 for z in a)for a in v)
def independent_reference(G,dims):
    """Minimize by a direct product over local symbols with physical tail values."""
    off=0;D={};T=[]
    index=[]
    for p in dims:
        index.append([(j,v>>off)for j,v in enumerate(G)if 0<(v>>off)<1<<p and (v>>off)<<off==v])
        off+=p
    chosen={j for a in index for j,v in a}
    T=[x for j,x in enumerate(G)if j not in chosen]
    start=0
    for p,local0 in zip(dims,index):
        acc=dict(D)
        for u in range(1,1<<p):
            z=u<<start
            W=sum((x&u).bit_count()%2 for j,x in local0)
            h=sum(1<<j for j,x in enumerate(T)if (x&z).bit_count()%2)
            acc[h]=min(acc.get(h,len(G)+1),W)
            for a,w in D.items():acc[a^h]=min(acc.get(a^h,len(G)+1),W+w)
        D=acc;start+=p
    return min(w+h.bit_count()for h,w in D.items())

def check_hidden():
    total=changed=forced=successful=dp=0
    for p in (3,4,5,6,7):
        B=p+5
        for L in (1,2,p-1):
            for form in ('hub','uniform','ring','even','simplex'):
                for mode in ('first','pieces','shuffle','last'):
                    for extra in ('inject','repeat') if L>=2 else ('inject',):
                        dims=[p]*B
                        G,H,E,T=instance(dims,min(2*p+2,(1<<p)-1),L,190242+total,rule=form,tail=extra,placement=mode)
                        first,_=tp.recover(G,p,only_first=True)
                        attempted=frozenset(frozenset(s)for s in first)
                        changed+=attempted!=E
                        if mode in ('first','pieces'):
                            assert attempted!=E;forced+=1
                        z=tp.solve(len(G),H,rank=p,detail=True,max_states=0,steps=0)
                        assert letters(z['sets'])==E and {i-1 for i in z['remaining']}==T,(p,L,mode,z)
                        assert z['exact'] and z['weight']==independent_reference(G,dims)
                        dp+=z['dp_steps']>0
                        total+=1;successful+=int(z['exact'])
    print('hidden homogeneous',total,'forced',forced,'first missed',changed,'final',successful,'DP work',dp)
    rng=random.Random(920600)
    correct=0
    for i in range(100):
        p=rng.choice([4,5,6,7]);B=12;L=rng.randrange(1,p)
        dims=[p]*5+[rng.randint(max(3,L),p)for u in range(B-5)]
        if i%2:dims=dims[::-1]
        G,H,E,T=instance(dims,[j+2 for j in dims],L,720600+i,placement='pieces')
        z=tp.solve(len(G),H,rank=p,detail=True,max_states=0,steps=0,extension=0 if L<5 else 13)
        assert letters(z['sets'])==E and z['exact']and z['weight']==independent_reference(G,dims)
        correct+=1
    print('hidden heterogeneous',correct)
    # At the boundary the promise is necessary for this recovery procedure.
    G,H,E,T=instance([4]*10,8,1,9857,tail='weak',placement='last')
    z=tp.solve(len(G),H,rank=4,detail=True,max_states=0,steps=0)
    assert letters(z['sets'])!=E
    assert z['exact']and z['weight']==independent_reference(G,[4]*10)
    print('weak tail missed, final certificate correct')

if __name__=='__main__':
    check_tiny()
    check_hidden()

