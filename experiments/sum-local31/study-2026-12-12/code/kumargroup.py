"""Deterministic stabilizer upper bounds on the minimum-support incidence system.
No graph package or group program is needed. The colour uses counts only.
"""
from gapverify import *
from collections import Counter
def refinement(C,anchors):
    # Initially remember degree and codegrees with individual fixed points.
    def compress(labels):
        d={}
        return [d.setdefault(x,len(d))for x in labels]
    co=compress(tuple([row[i]]+[row[j]for j in anchors])for i,row in enumerate(C))
    trace=[1+max(co)]
    while True:
        nc=compress((co[i],tuple(sorted(zip(co,rr))))for i,rr in enumerate(C))
        if nc==co:return co,trace
        assert max(nc)>max(co)
        co=nc;trace.append(1+max(co))
def coord(N,X,m,u,tag):
    assert len(set(X))==len(X)>0 and not any(x>>N for x in X)
    # Transpose using packed bytes for longer spectra.
    columns=[int.from_bytes(bytes(sum(1<<l for l,x in enumerate(X[j:j+8])if x>>i&1)
            for j in range(0,len(X),8)),'little')for i in range(N)]
    C=[[(c&d).bit_count()for c in columns]for d in columns]
    colors=[];chains=[]
    for anchors in ([],[0],[0,1]):
        co,tr=refinement(C,anchors)
        colors.append(co);chains.append('/'.join(map(str,tr)))
    # These are upper bounds for the indicated orbit sizes, not assumed equal.
    b0=colors[0].count(colors[0][0]);b1=colors[1].count(colors[1][1])
    fixed=len(set(colors[2]))
    mult=1
    while pow(u,mult,m)!=1:mult+=1
    minimum=m*mult
    if fixed==N:assert b0*b1>=minimum
    size=b0*b1 if fixed==N and b0*b1==minimum else None
    d=X[0].bit_count()
    assert all(x.bit_count()==d for x in X)
    return dict(n=N,k=m,stage=tag,d=d,A=len(X),span=rank(X),augspan=rank(x|(1<<N) for x in X),
            degrees='/'.join(str(C[i][i])for i in range(0,N,m)),
            colors0=chains[0],colors1=chains[1],colors2=chains[2],orbit0=b0,orbit1=b1,discrete=int(fixed==N),
            subgroup=minimum,full=size)
def words(n,filename):
    g,d=generator(n);k=len(g);roots=[int(line.split()[1])for line in Path('logs',filename).read_text().splitlines()if line.startswith('M ')]
    a=[]
    for y in roots:
        assert canonical(y,k)==y
        a.extend(lift(z,g)for z in {rotate(y,k,j)for j in range(k)})
    assert len(set(a))==len(a) and min(v.bit_count()for v in a)==d
    return a
def basic():
    rows=[];more=[]
    for n,(k,a,_)in NAMES.items():
        g,d=generator(n);X=words(n,f'gsi{n}-gap.log');mask=(1<<k)-1
        z=coord(n,X,k,a,'original')
        assert z['span']==k and z['full']
        print(z,flush=True);rows.append(z)
        blocks=Counter(tuple(((x>>j)&mask).bit_count()for j in range(0,n,k))for x in X)
        for key,c in sorted(blocks.items()):more.append(dict(n=n,m=k,weights=' '.join(map(str,key)),count=c))
    save('kumar-group',rows);save('kumar-blocks',more)
def extended():
    rows=[]
    for n,(k,a,_)in NAMES.items():
        if n%k or not generator(n)[1]%2:continue
        X=words(n,f'spec{n}-gap.log')
        Y=[x|((x.bit_count()%2)<<n)for x in X]
        Z=[x for x in X if not x.bit_count()%2]
        for N,col,stage in ((n+1,Y,'extended'),(n,Z,'even')):
            r=coord(N,col,k,a,stage);r['k']=k if stage=='extended'else k-1
            rows.append(r);print(r,flush=True)
    save('kumar-extra-group',rows)
if __name__=="__main__":
    import sys
    if len(sys.argv)>1:extended()
    else:basic()
