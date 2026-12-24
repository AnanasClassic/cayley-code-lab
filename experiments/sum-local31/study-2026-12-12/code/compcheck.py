from pathlib import Path
import tempfile,random,time,os,subprocess
from panels import rawtext,random_rows
from coveraudit import gen
def run(base='build/companion',limit=160):
    r=random.Random(6517921)
    events=layers=cnt=words=0
    with tempfile.TemporaryDirectory()as d:
        H=Path(d)/'mat.txt'
        for i in range(limit):
            n=r.randint(4,27);k=min(n-1,r.randint(1,13))
            h=random_rows(n,k,r)
            h.extend([r.choice(h),0,h[0]^h[-1]])
            data=rawtext(n,h);H.write_bytes(data)
            _,_,G,C=gen(data);assert len(G)==k
            T=[0,(1<<n)-1,r.getrandbits(n),r.getrandbits(n),r.getrandbits(n)][i%5]
            sets=[0]*5;mins=[1025]*5
            v=0
            for j in range(1,1<<k):
                v^=G[(j&-j).bit_length()-1];words+=1
                t=(v&~T).bit_count()
                if t<=4:
                    sets[t]+=1;mins[t]=min(mins[t],v.bit_count())
            for q in range(5):
                mode=f'o-4-{q}-13-9-66-'+f'{T:0{n}b}'[::-1]
                cmd=[base,str(H),mode,str(i),'50','0']
                out=subprocess.run(cmd,capture_output=True,text=True,env={**os.environ,'VALIDATE':'1'})
                assert out.returncode==0,(i,mode,out.stderr)
                lines=[x.split()for x in out.stdout.splitlines()]
                ct=next(z[2:]for z in lines if z[:2]==['F','exact'])
                m,s,b,e,done,w,*counts=map(int,ct[:-1])
                assert done and m==T.bit_count()and s+b==m and b+e==k and (1<<b)-1==sets[0]
                assert w==min(mins[:q+1]) and counts==sets[:q+1]+[0]*(4-q),(i,mode,w,counts,sets)
                end=next(z for z in lines if z[:2]==['F','end'])
                assert int(end[2])==(13 if e else 0)
                prev=n+1
                for a in lines:
                    if a[0]!='W':continue
                    wt=int(a[2]);x=sum(1<<(int(j)-1)for j in a[3:])
                    assert 0<wt==x.bit_count()==len(a[3:])<prev and all((v&x).bit_count()%2==0 for v in h)
                    events+=1;prev=wt
                assert int(end[-2])==prev
                layers+=1;cnt+=sum(counts)
    print(limit,'matrices',words,'enumerated words,',layers,'radii,',cnt,'exact witnesses across runs,',events,'improvements',flush=True)
if __name__=='__main__':run()
