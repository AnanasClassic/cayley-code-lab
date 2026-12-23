"""Independent differential check and microbenchmarks of projected enumeration."""
import sys,tempfile,subprocess,random,math,json,collections,itertools,time
from pathlib import Path
from coveraudit import gen,rank
from panels import rawtext,random_rows,check_from_gen
from functools import reduce
from operator import xor
def one(exe,where,rng,h,seed,pos,ext):
    where.write_bytes(h)
    n,rows,g,col=gen(h);m=len(pos);k=len(g);u=sum(1<<j for j in pos);even=not reduce(xor,(col[j]for j in pos),0)
    s=rank(col[j]for j in pos);expected=[set()for _ in range(m+1)]
    x=0
    for i in range(1,1<<k):
        x^=g[(i&-i).bit_length()-1];expected[(x&u).bit_count()].add(x)
    cmds=[];meta=[]
    for t in range(m+1):
        a=max(1,(t+1)//2)
        params=[(0,t//2,0),(1,a,1),(1,a,6),(1,a,255),(2,0,0),
                (3,t//2+1,m//2),(4,t//2+1,m//2),(3,max(1,t//2),max(1,m//3)),
                (5,100,0),(5,175,0),(5,60,0)]
        if t>=2 and ext:
            params+=[(d,rng.randint(max(1,t-8),min(8,t-1)),rng.randint(2,m))for d in (0,1)]
        for d,p,b in params:
            args=[-1,m,t,d,p,b,1,1,*pos]
            cmds.append(' '.join(map(str,args)));meta.append((t,d,p,b))
    out=subprocess.run([exe,str(where),str(seed)],input='\n'.join(cmds)+'\n',text=True,capture_output=True)
    assert not out.returncode,(seed,n,k,m,out.stderr,out.stdout[-600:])
    got=collections.Counter();idx=0;events=0
    for l in out.stdout.splitlines():
        if l.startswith('X '):
            got[int(l.split()[1][::-1],2)]+=1;events+=1
        else:
            assert l.startswith('Y ')
            y=list(map(int,l.split()[1:-2]));t,d,p,b=meta[idx];idx+=1
            assert y[:8]==[m,m-s,k-s,int(even),t,d,p,b],y
            want=expected[t]
            assert got.keys()==want,(n,k,m,t,d,p,b,seed,sorted(want-got.keys())[:3],sorted(got.keys()-want)[:3])
            assert y[14]==sum(got.values()) and (d in (1,2) or y[14]==len(want))
            if t>0:assert max(got.values(),default=1)<=(1 if d==0 else t if d==1 else m)
            assert y[12]==y[14]+int(t==0)
            got.clear()
    assert idx==len(cmds) and not got
    return idx,events,(int(even),int(k>s),int(n-m>64))
def tests(num=104,exe='build/projtest'):
    rng=random.Random(921347)
    total=0;ev=0;profile=collections.Counter()
    with tempfile.TemporaryDirectory(dir='build')as tmp:
        f=Path(tmp)/'tiny.txt'
        for i in range(num):
            m=rng.randrange(1,17)if i>16 else max(1,i)
            n=m+rng.choice([1,2,8,15,62,64,65,112,128]);k=rng.randrange(1,min(11,n-1,m+9)+1)
            pos=rng.sample(range(n),m);t=rng.randrange(2**32)
            if i%4==0:
                rows=random_rows(n,k,rng)
                h=rawtext(n,rows)
            else:
                p=sum(1<<j for j in pos);cols=[]
                for b in range(k):
                    x=rng.getrandbits(n)
                    if i%4==1 and b<min(k-1,n-m):x&=~p
                    if i%4==2 and (x&p).bit_count()%2:x^=1<<pos[-1]
                    cols.append(x)
                if not any(cols):cols=[1<<next(x for x in range(n)if x not in pos)]
                h=rawtext(n,check_from_gen(n,cols))
            r,z,c=one(exe,f,rng,h,t,pos,i%2==0);total+=r;ev+=z;profile[c]+=1
    print('projected',num,'matrices',total,'layers',ev,'words; (even, lift, wide)',dict(sorted(profile.items())))
if __name__=='__main__':tests(*[int(v)for v in sys.argv[1:]])
