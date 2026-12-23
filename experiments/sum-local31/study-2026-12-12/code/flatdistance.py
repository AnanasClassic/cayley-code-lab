"""Short codewords from parity checks via local subspaces. Python >= 3.10.

Every finite bound is deterministic. Input is a 0/1 text file or an integer
or pattern Matrix Market coordinate matrix. Output support is one based.
"""
from collections import Counter, deque
from pathlib import Path
import argparse, json, time, sys

def ones(z):
    while z:
        a=z&-z
        yield a.bit_length()-1
        z^=a

def read_checks(path):
    with open(path,'r',encoding='utf-8-sig')as f:
        first=next((x for x in f if x.strip()),'').strip()
        if first.lower().startswith('%%matrixmarket'):
            header=first.lower().split()
            if header[:3]!=['%%matrixmarket','matrix','coordinate'] or header[3:]not in (
                    ['integer','general'],['pattern','general']):
                raise ValueError('Expected a general integer or pattern coordinate matrix')
            lines=(x for x in f if x.strip()and not x.lstrip().startswith('%'))
            m,n,z=map(int,next(lines).split())
            if min(m,z)<0 or n<1:raise ValueError('Invalid matrix dimensions')
            rows=[set()for _ in range(m)]
            count=0
            for line in lines:
                if header[3]=='integer':i,j,v=map(int,line.split())
                else:i,j=map(int,line.split());v=1
                if not (1<=i<=m and 1<=j<=n):raise ValueError('Index out of bounds')
                if v%2:rows[i-1].symmetric_difference_update([j-1])
                count+=1
            if count!=z:raise ValueError('Incorrect number of entries')
            return n,[tuple(sorted(s))for s in rows]
        from itertools import chain
        n=None;rows=[]
        for x in chain([first],f):
            x=''.join(x.split())
            if not x:continue
            if n is None:n=len(x)
            if set(x)-{'0','1'} or len(x)!=n:raise ValueError('Expected rectangular 0/1 rows')
            rows.append(tuple(i for i,v in enumerate(x)if v=='1'))
        if n is None:raise ValueError('Empty file')
        return n,rows

def total_xor(src):
    z=0
    for v in src:z^=v
    return z

class Span:
    """Track independent vectors and coordinates in their order of insertion."""
    def __init__(self):
        self.piv={}
        self.basis=[]
    def add(self,v):
        w=v;a=0
        while w:
            i=w.bit_length()-1
            if i not in self.piv:
                b=1<<len(self.basis)
                self.piv[i]=(w,a^b)
                self.basis.append(v)
                return True,b
            u,b=self.piv[i]
            w^=u;a^=b
        return False,a
    def coords(self,v):
        ok,x=self.add(v)
        if ok:raise ValueError('Vector outside span')
        return x

def expand(basis):
    rows=[0]
    for v in basis:rows += [z^v for z in rows]
    return rows

def generator(n,rows):
    """Peel singleton columns, eliminate remaining rows, then undo the peeling."""
    degree=[0]*n
    owner=[0]*n
    for i,row in enumerate(rows):
        for j in row:degree[j]+=1;owner[j]^=i
    todo=deque(j for j in range(n)if degree[j]==1)
    used=bytearray(len(rows))
    pending=[]
    free=bytearray([1])*n
    while todo:
        j=todo.popleft()
        if degree[j]!=1:continue
        i=owner[j]
        assert not used[i]
        pending.append((j,i))
        used[i]=1;free[j]=0
        for a in rows[i]:
            degree[a]-=1;owner[a]^=i
            if degree[a]==1:todo.append(a)
    core=[j for j in range(n)if degree[j]]
    num={j:v for v,j in enumerate(core)}
    piv={}
    for i,row in enumerate(rows):
        if used[i]:continue
        v=sum(1<<num[j] for j in row)
        while v:
            a=v.bit_length()-1
            if a in piv:v^=piv[a]
            else:
                piv[a]=v
                free[core[a]]=0
                break
    G=[0]*n;k=0
    for j in range(n):
        if free[j]:
            G[j]=1<<k;k+=1
    for a,v in sorted(piv.items()):
        G[core[a]]=total_xor(G[core[i]]for i in ones(v^(1<<a)))
    for j,i in reversed(pending):
        G[j]=total_xor(G[a]for a in rows[i]if a!=j)
    assert n-k==len(pending)+len(piv)
    assert not any(total_xor(G[j]for j in row)for row in rows)
    return G,k,len(pending)

def discover(G,minimum=3,maximum=12,percent=80,anchors=2000):
    """Find disjoint dense pieces of low-dimensional binary subspaces."""
    if not (2<=minimum<=maximum<=18 and 1<=percent<=100):raise ValueError('Invalid discovery parameters')
    # A nearly full flat may have a few unrelated columns meeting it in a
    # triangle. Try another anchor whenever the star has unusually high rank.
    counts=Counter(x for x in G if x)
    left=dict.fromkeys(counts)
    groups=[];probes=0
    min_size=(percent*((1<<minimum)-1)+99)//100
    for x in counts:
        if len(left)<min_size or probes>=anchors:break
        if x not in left:continue
        probes+=1
        near=[v for v in left if v^x in left]
        if len(near)+1<2*min_size-((1<<minimum)-1)or len(near)+1>=(1<<maximum):continue
        # Possible dimension must also fit the number of unspoiled pairs.
        local=Span();local.add(x)
        for v in near:
            local.add(v)
            if len(local.basis)>maximum:break
        d=len(local.basis)
        if not minimum<=d<=maximum:continue
        size=(1<<d)-1
        if 100*(len(near)+1)<(2*percent-100)*size:continue
        part=[v for v in expand(local.basis)if v in left]
        if 100*len(part)<percent*size:continue
        for v in part:del left[v]
        groups.append((local.basis,part))
    return groups,probes

def linear_table(local,rank):
    """Cost of each of the 2**rank assignments by a Walsh transform."""
    n=1<<rank
    a=[0]*n
    for col,freq in local:a[col]+=freq
    total=sum(a);h=1
    while h<n:
        for i in range(0,n,2*h):
            for j in range(i,i+h):a[j],a[j+h]=a[j]+a[j+h],a[j]-a[j+h]
        h*=2
    assert a[0]==total
    return [(total-x)//2 for x in a]

def prepare(G,k,groups,max_free=10):
    """Express any compatible joint local assignment plus the unmeasured bits."""
    counts=Counter(x for x in G if x)
    space=Span()
    unassigned=dict.fromkeys(counts)
    local=[]
    links=[]
    measures=0
    def add(basis,part):
        nonlocal measures
        loc=Span()
        ids=[]
        for v in basis:
            added,_=loc.add(v)
            assert added
            inserted,mask=space.add(v)
            if inserted:ids.append(mask)
            else:
                links.append(mask);ids.append(-(len(links)))
            measures+=1
        cost=linear_table([(loc.coords(v),counts[v])for v in part],len(basis))
        assert not cost[0]and min(cost[1:])>=1
        local.append((basis,ids,cost))
        for v in part:del unassigned[v]
    for basis,part in groups:add(basis,part)
    initial=k-len(space.basis)
    if initial>max_free:
        # Keep the unassigned nullspace small without relying on general
        # position. Outside the structured case ordinary bits still work.
        for v in list(unassigned):
            w=v
            while w:
                i=w.bit_length()-1
                if i not in space.piv:break
                w^=space.piv[i][0]
            if w:add([v],[v])
            if len(space.basis)==k:break
    r=len(space.basis)
    rest=[j for j,v in enumerate(G)if v and v in unassigned]
    for j in rest:
        if len(space.basis)==k:break
        space.add(G[j])
    assert len(space.basis)==k and len(links)==measures-r and k-r<=max_free
    tail=[0]*k
    for i,j in enumerate(rest):
        for a in ones(space.coords(G[j])):tail[a]|=1<<i
    mismatch=[0]*k
    for i,v in enumerate(links):
        for a in ones(v):mismatch[a]|=1<<i
    # Each entry is (intrinsic cost, syndrome, tail, basis readings).
    lists=[]
    for basis,ids,cost in local:
        S=expand([mismatch[j.bit_length()-1]if j>=0 else 1<<(-1-j)for j in ids])
        T=expand([tail[j.bit_length()-1]if j>=0 else 0 for j in ids])
        Y=expand([max(j,0)for j in ids])
        V=sorted((cost[u],S[u],T[u],Y[u])for u in range(1,len(cost)))
        lists.append(V)
    lists.sort(key=lambda v:(v[0][0],len(v)))
    free=[(v,u<<r)for u,v in enumerate(expand(tail[r:]))]
    assert len({x for x,y in free})==len(free)
    return space,lists,free,dict(residual=initial,free=k-r,relations=len(links),groups=len(lists),tail=len(rest))

def enumerate_local(lists,free,limit,layers,initial):
    """Enumerate by active groups. All skipped tails satisfy the group bound."""
    n=len(lists);best,Y=initial;trials=0;checked=0;profile=[[0,best]]
    costs=[a[0][0]for a in lists]
    def finish(level,reason):
        lb=min(best,sum(costs[:level+1]))if level<n else best
        return best,Y,dict(lower=lb,exact=lb==best,layers_complete=level,stopped=reason,
                           examined=trials,compatible=checked,trajectory=profile)
    def consider(c,v,y):
        nonlocal best,Y,checked
        for b,u in free:
            if not y and not u:continue
            checked+=1
            w=c+(v^b).bit_count()
            if w<best:
                best=w;Y=y^u;profile.append([trials,w])
                if best==c:break
    consider(0,0,0)
    if not n or best<=costs[0]:return finish(0,'bound')
    for L in lists:
        if L[0][0]>=best:break
        for c,s,v,y in L:
            if c>=best:break
            trials+=1
            if s==0:consider(c,v,y)
    if n==1 or best<=sum(costs[:2]):return finish(1,'bound')
    if layers>=2:
        for i,A in enumerate(lists):
            if 2*costs[i]>=best:break
            for j in range(i+1,n):
                if costs[i]+costs[j]>=best:break
                B=lists[j]
                for a,s,x,y in A:
                    if a+costs[j]>=best:break
                    if limit and trials>=limit:return finish(1,'limit')
                    for b,u,w,z in B:
                        if a+b>=best:break
                        trials+=1
                        if s==u:
                            if len(free)==1:
                                checked+=1
                                wt=a+b+(x^w).bit_count()
                                if wt<best:
                                    best=wt;Y=y^z;profile.append([trials,wt])
                            else:consider(a+b,x^w,y^z)
        if n<=2 or best<=sum(costs[:3]):return finish(2,'bound')
    def dfs(start,h,c,s,x,y):
        nonlocal trials
        if not h:
            trials+=1
            if s==0:consider(c,x,y)
            return True
        for i in range(start,n-h+1):
            floor=c+sum(costs[i+1:i+h])
            if floor+costs[i]>=best:break
            for a,u,w,z in lists[i]:
                if floor+a>=best:break
                if limit and trials>=limit:return False
                if not dfs(i+1,h-1,c+a,s^u,x^w,y^z):return False
        return True
    for h in range(3,min(layers,n)+1):
        if not dfs(0,h,0,0,0,0):return finish(h-1,'limit')
        if n==h or best<=sum(costs[:h+1]):return finish(h,'bound')
    return finish(min(layers,n),'layers')

def solve(n,rows,*,minimum=3,maximum=12,percent=80,anchors=2000,max_free=10,limit=40000000,layers=2):
    if layers<1 or max_free<0 or max_free>20 or limit<0 or anchors<0:raise ValueError('Invalid search options')
    begin=time.monotonic()
    G,k,peel=generator(n,rows)
    rec=dict(n=n,k=k,peeled=peel)
    if not k:return dict(rec,weight=None,support=[],lower=None,exact=True,stopped='trivial kernel')
    groups,hits=discover(G,minimum,maximum,percent,anchors)
    rec.update(anchors=hits,found=len(groups),ranks=dict(sorted(Counter(len(b)for b,a in groups).items())))
    space,lists,free,obs=prepare(G,k,groups,max_free)
    rec.update(obs)
    # A row always exists even when all one- and two-group assignments
    # are incompatible. Include the best systematic row as an incumbent.
    single=[0]*k
    coord=[space.coords(v)for v in G]
    for v in coord:
        for j in ones(v):single[j]+=1
    j=min(range(k),key=single.__getitem__)
    w,y,out=enumerate_local(lists,free,limit,layers,(single[j],1<<j))
    assert 1<=out['lower']<=w
    S=[i+1 for i,c in enumerate(coord)if (c&y).bit_count()%2]
    T=set(S)
    if len(S)!=w or any(sum(j+1 in T for j in row)%2 for row in rows):
        raise ArithmeticError('Witness verification failed')
    rec.update(out)
    return dict(rec,weight=w,support=S,row_bound=single[j],seconds=round(time.monotonic()-begin,6))

if __name__=='__main__':
    a=argparse.ArgumentParser(description=__doc__)
    a.add_argument('matrix',type=Path)
    for name,v in [('minimum',3),('maximum',12),('percent',80),('anchors',2000),
                   ('max-free',10),('limit',40000000),('layers',2)]:
        a.add_argument('--'+name,type=int,default=v)
    opt=vars(a.parse_args());file=opt.pop('matrix')
    t=time.monotonic()
    result=solve(*read_checks(file),**opt)
    result['including_read']=round(time.monotonic()-t,6)
    print(json.dumps(result,ensure_ascii=False))

