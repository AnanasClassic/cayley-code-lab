"""Independent brute force on small QC instances. Each search starts from H, not d."""
from pathlib import Path
import tempfile,json,os,subprocess,random,sys,collections
from make_exact import lifted
def gray(raw):
    a=[int(r[::-1],2)for r in raw.splitlines()];n=len(raw.splitlines()[0])
    rows=a[:];free=[];piv=[]
    for j in range(n):
        pos=len(piv)
        h=next((i for i in range(pos,len(a)) if (a[i]>>j)&1),None)
        if h is None:
            free.append(j);continue
        a[h],a[pos]=a[pos],a[h]
        piv.append(j)
        for t in range(len(a)):
            if t!=pos and (a[t]>>j)&1:a[t]^=a[pos]
    if len(free)>20:return None
    cols=[(1<<j)|sum(1<<v for i,v in enumerate(piv) if a[i]>>j&1)for j in free]
    assert all(not (q&h).bit_count()%2 for q in cols for h in rows)
    small=n+1;result=set();v=0
    for i in range(1,1<<len(free)):
        v^=cols[(i&-i).bit_length()-1]
        w=v.bit_count()
        if w<small:small=w;result.clear()
        if w==small:result.add(v)
    return small,result,len(free)
def simple(E,z):
    for i in range(len(E)):
        for j in range(i):
            if len({(a-b)%z for a,b in zip(E[i],E[j])})!=len(E[i]):return False
    return True
def tests(extra):
    rng=random.Random(301791)
    cases=[]
    for J in [3,4]:
        for z in [3,5,7,11,13,17,19]:
            for L in range(2,min(z,6)+1):
                t=rng.sample(range(z),L); s=[rng.randrange(z) for i in t]
                rows=rng.sample(range(z),J) if J<=z else [0]*J
                E=[[(b*a+c)%z for a,c in zip(t,s)]for b in rows]
                cases.append((E,z))
        for _ in range(60):
            L=rng.randint(2,7);z=rng.randint(1,12)
            E=[[rng.randrange(z)for b in range(L)] for _ in range(J)]
            cases.append((E,z))
    cnt=collections.Counter();tot=0
    with tempfile.TemporaryDirectory(dir="build") as d:
        path=Path(d)/'test.txt'
        for E,z in cases:
            J=len(E); L=len(E[0]);raw=lifted(E,z)
            res=gray(raw)
            if res is None:continue
            w,x,k=res
            if not x or w>24:continue
            path.write_bytes(raw)
            assert w%2==0
            cnt[f'J{J}']+=1
            env=dict(os.environ,VALIDATE='1')
            if J==3:
                for order in ["012","120","201"]:
                    got=subprocess.check_output(['build/cycles',path,order,'24'],text=True,env=env,timeout=180)
                    support=set()
                    for row in got.splitlines():
                        a=row.split()
                        if a[0]=='W':
                            ids=[int(p)-1 for p in a[2:]]
                            for t in range(z):
                                support.add(sum(1<<((v//z)*z+((v+t)%z))for v in ids))
                    assert support==x and int(got.splitlines()[-1].split()[3])==len(x),(E,z,w,got)
                    cnt["cycle runs"]+=1
            configs=[('branch',3)]
            if simple(E,z):configs+=[('pack',31),('pack',41),('shrink',21),*extra]
            for app,r in configs:
                for c in ([w-2] if w>2 else [])+[w]:
                    got=subprocess.check_output(['build/'+app,str(path),str(J),str(c),str(r)],text=True,env=env,timeout=180)
                    p=got.splitlines()[-1].split()
                    assert int(p[1])==c and p[0]==('WORD' if w==c else 'EXCLUDED')
                    if c==w:
                        y=next(l for l in got.splitlines() if l.startswith('W ')).split()
                        assert int(y[1])==w and sum(1<<(int(i)-1)for i in y[2:]) in x
                    cnt[app+'-'+str(r)]+=1
            tot+=2**k-1
    print(json.dumps(dict(cnt),sort_keys=True),'actual nonzero words checked',tot)
if __name__=="__main__":tests([(a.split(':')[0],int(a.split(':')[1])) for a in sys.argv[1:]])
