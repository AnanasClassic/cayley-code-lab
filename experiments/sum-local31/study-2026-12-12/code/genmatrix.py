"""Same systematic generator convention as distance-week/native.py dual()."""
def dual(lines):
    b=lines[0];n=len(b)
    a=[int(s[::-1],2)for s in lines];piv=[];free=[]
    for j in range(n):
        k=len(piv)
        hit=next((i for i in range(k,len(a))if a[i]>>j&1),None)
        if hit is None:free.append(j);continue
        a[k],a[hit]=a[hit],a[k]
        for i in range(len(a)):
            if i!=k and a[i]>>j&1:a[i]^=a[k]
        piv.append(j)
    return [f'{v:0{n}b}'[::-1]for v in [(1<<f)|sum(((a[i]>>f)&1)<<p for i,p in enumerate(piv)) for f in free]]
def generator(raw,h):
    g=dual(raw.splitlines())
    assert len(g)==h['k'] and len(g[0])==h['n']
    return g
def check(raw,h,g):
    v=[int(q,2)for q in raw.splitlines()];k=len(g);n=h['n']
    assert k==h['k'] and all(len(r)==n for r in g)
    b={}
    for s in g:
        x=int(s,2)
        assert not any((x&u).bit_count()%2 for u in v)
        while x and x.bit_length() in b:x^=b[x.bit_length()]
        assert x
        b[x.bit_length()]=x
    assert len(b)==k
