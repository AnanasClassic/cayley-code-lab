from pathlib import Path
from test_exact import gray
from collections import Counter
import json, tempfile, os, sys, subprocess, random
def decode(out,raw,z):
    a=out.splitlines()[-1].split()
    if a[0]not in ('LOWER','EXACT','WITNESS'):raise ValueError(a)
    d,total,num,nodes=map(int,a[1:5]);b=set()
    rows=[int(r[::-1],2)for r in raw.splitlines()];n=len(raw.splitlines()[0])
    for s in out.splitlines()[:-1]:
        t=s.split();assert t[0]=='W';per=int(t[1]);w=[int(x)-1 for x in t[2:]]
        assert len(w)==len(set(w))==d and w==sorted(w) and 0<=min(w)<=max(w)<n
        x={sum(1<<(p-p%z+(p+j)%z)for p in w)for j in range(z)}
        assert len(x)==per and not b.intersection(x)
        assert all(v.bit_count()==d and all((v&u).bit_count()%2==0 for u in rows)for v in x)
        b.update(x)
    assert total==len(b) and num==len(out.splitlines())-1
    assert (a[0]=='LOWER')==(not b)
    return d,b,nodes
def test(exe='build/irrexact',num=220):
    rng=random.Random(3013149);report=Counter()
    with tempfile.TemporaryDirectory()as root:
        f=Path(root,'H')
        for s in range(num):
            z=rng.choice([1,1,1,2,3,4,5,6,7,8])
            m=rng.randint(1,min(11,max(1,21//z)));u=rng.randint(1,max(2,22//z))
            n=u*z
            p=rng.choice([.08,.15,.25,.3,.38,.45,.5,.75,.9])
            rows=[]
            for _ in range(m):
                x=[j for j in range(n)if rng.random()<p]
                rows+=[sum(1<<(j-j%z+(j+t)%z)for j in x)for t in range(z)]
            h=''.join(f"{r:0{n}b}"[::-1]+"\n"for r in rows).encode()
            g=gray(h)
            if not g:continue
            d,b,k=g;report['matrices']+=1;report['words']+=(1<<k)-1
            if not b:report['trivial_kernel']+=1
            if d==1:report['zero_coordinates']+=1
            f.write_bytes(h)
            for mode in range(6):
                cap=min(n,max(1,d+[-1,0,1,2,3,4][(mode+s)%6]))
                q=subprocess.run([exe,str(f),str(z),str(cap),str(mode),str((s+mode)%5)],text=True,capture_output=True,env={**os.environ,'VALIDATE':'1'})
                assert not q.returncode,(s,q.stderr)
                dist,got,_=decode(q.stdout,h,z)
                assert (dist,got)==(min(cap+1,d),b if cap>=d else set()),(s,z,d,mode,cap,q.stdout)
                report['checks']+=1
    print(report)
    Path('tables/irrexact-test.json').write_text(json.dumps(report,indent=2)+'\n')
if __name__=="__main__":test(*sys.argv[1:])
