from mergepanel import fresh
from blockcheck import *
from xmake import replace as sub
def coefficient(m,u,rng):
    orbits=[];seen=set()
    for i in range(m):
        if i not in seen:
            x=i;r=0
            while x not in seen:
                seen.add(x);r|=1<<x;x=x*u%m
            assert x==i;orbits.append(r)
    assert len(orbits)>=5
    for _ in range(5000):
        v=sum(w for w in orbits if rng.getrandbits(1))
        if v.bit_count()<3 or v.bit_count()>m-2:continue
        if rank(rotate(v,m,r)for r in range(m))==m:return rotate(v,m,rng.randrange(m))
    raise RuntimeError((m,u))
def item(i,j):
    l=[2,3,4,5,6,3,4,3][i]
    rng=random.Random(74102911+10000*i+j)
    lo,hi={2:(42,64),3:(34,54),4:(30,46),5:(26,42),6:(23,39)}[l]
    choices=list(range(lo,hi+1))
    u=1
    if i in (5,6):
        opt={m:[v for v in range(2,m)if pow(v,3,m)==1]for m in choices}
        choices=[m for m in choices if opt[m]]
        m=choices[j%len(choices)];u=rng.choice(opt[m])
    else:
        m=choices[round(j*(hi-lo)/19)]
        if i==7:u=m-1
    family=('cis'if i<5 else 'mult'if i<7 else 'reversal')+str(l)
    n=m*l
    # Change individual phases and block order. The first systematic row is
    # obtained only by inverting the observed leading circulant.
    blocks=[coefficient(m,u,rng)for t in range(l)]
    rng.shuffle(blocks)
    g=[sum(rotate(v,m,r)<<(b*m)for b,v in enumerate(blocks))for r in range(m)]
    h=check_from_gen(n,g);assert rank(g)==m and rank(h)==n-m
    for _ in range(9*len(h)):
        x,y=rng.sample(range(len(h)),2);h[x]^=h[y]
    rng.shuffle(h)
    raw=rawtext(n,h);assert canonical(raw)[1]==n-m
    name=f'cisgrid{i:02d}{j:03d}';path=Path('inputs',name+'.txt')
    if path.exists():assert path.read_bytes()==raw
    else:path.write_bytes(raw)
    return dict(id=name,n=n,k=m,r=n-m,family=family,u=u,l=l,sha=digest(raw),rref=canonical(raw)[2])
def main():
    a=[item(i,j)for i in range(8)for j in range(20)];fresh('cisgrid',a)
    print([(k,min(x[k]for x in a),max(x[k]for x in a))for k in('n','k')])
    Path('cisgrid.json').write_text(json.dumps(a,indent=2)+'\n')
    s=Path("blockrun.py").read_text()
    s=sub(s,"if label=='kumar':\n                if n<=152:", """if label=='cisgrid':
                methods+=[('scalar',2,1,3,1),('scalarNoTie',2,0,3,1),('proofNoTie',2,0,3,0),('proofAnchor',1,1,3,0)]
            if label=='kumar':
                if n<=152:""")
    Path("cisrun.py").write_text(s)
    Path("cis.sh").write_text(Path("blockrun.sh").read_text().replace("blockrun.py","cisrun.py"))
    from cisrun import plan
    plan("cisgrid")
if __name__=="__main__":main()
