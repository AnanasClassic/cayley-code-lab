"""Verify the original public generators, then write H from G in a separate step.
K. Kumar, Candidate binary linear codes (GSI-R-0017, 2026).
https://generalised.si/research/candidate-binary-codes
Only numeric data. No external software is involved.
"""
from panels import *
import urllib.request
URL="https://generalised.si/files/candidate-binary-codes/"
NAMES={111:(37,10,"ca79c355ea912a32de2de6d74b7c0f154a25d1f0d8e65ad885c5d4b7c889e513"),
152:(38,7,"00005790aa81b6d4f871fc149c24f1ea9a40d83ca6a41d8a4891780405593587"),
159:(53,10,"aeecd00a9c4c665c6bd30405feac195fdba6327a98f88d19db9ee1559c1cc598"),
172:(43,6,"8ae5e0c80d6408cb52e2548ad47947118be0d9b616b947e8995f68c4ab38d836"),
174:(58,7,"713b8ec45c47ad5b001c4e1caa11b87ef9624ce323123e721ab93fefc5926f0e")}
PREV={111:4292,152:6460,172:6536}
def generator(n):
    k,u,sha=NAMES[n];file=f"cert_{n}_{k}_u{u}.json"
    path=Path("source/gsi",file)
    if not path.exists():
        path.parent.mkdir(exist_ok=True,parents=True)
        b=urllib.request.urlopen(URL+file,timeout=30).read()
        assert digest(b)==sha
        path.write_bytes(b)
    data=path.read_bytes();assert digest(data)==sha
    a=json.loads(data);g=[int(z,16)for z in a['rows']]
    assert n==a['n'] and k==a['k']==len(g)==rank(g) and n%k==0
    mask=(1<<k)-1
    assert all(v.bit_length()<=n and v&mask==1<<i for i,v in enumerate(g))
    for j in range(0,n,k):
        rows=[(v>>j)&mask for v in g];assert rank(rows)==k
        assert rows==[rotate(rows[0],k,i)for i in range(k)]
        assert rows[0]==sum(1<<((u*i)%k)for i in range(k) if rows[0]>>i&1)
    return g,a['claim_d']
def inputs():
    out=[]
    for n,(k,u,sha) in NAMES.items():
        g,d=generator(n)
        h=check_from_gen(n,g)
        assert len(h)==rank(h)==n-k and not any((x&v).bit_count()%2 for v in g for x in h)
        raw=rawtext(n,h);name=f'kumar{n}'
        p=Path('inputs',name+'.txt')
        if p.exists():assert p.read_bytes()==raw
        else:p.write_bytes(raw)
        out.append(dict(id=name,n=n,k=k,r=n-k,u=u,source_sha=sha,sha=digest(raw),rref=canonical(raw)[2],d_reference=d,A_reference=PREV.get(n)))
    Path('kumar.json').write_text(json.dumps(out,indent=2)+'\n')
    print([(o['id'],o['n'],o['k'],o['sha'][:10]) for o in out])
if __name__=="__main__":inputs()
