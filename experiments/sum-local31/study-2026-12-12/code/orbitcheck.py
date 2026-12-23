"""Exhaustive end-to-end coverage and affine image lift checks on small codes."""
import subprocess,sys,tempfile,random,itertools,collections,math
from pathlib import Path
from imageaudit import cycle,verify
from panels import circulant,rawtext
from coveraudit import gen,brute
import roofaudit
def rotate(x,m,z,delta):
    return sum(((x>>j)&1)<<cycle(j,z,delta) for j in range(m))
def test(num=84):
    rng=random.Random(822621)
    seen=collections.Counter();tot=collections.Counter()
    with tempfile.TemporaryDirectory(dir='build')as root:
        path=Path(root,'H')
        for it in range(num):
            z=rng.randint(3,10)
            r=rng.randint(1,min(11//z,3));l=r+rng.randint(1,2);m=l*z
            h=circulant(rng,l-r,l,z)
            if it%3==0:h.append((1<<m)-1)
            raw=rawtext(m,h);path.write_bytes(raw)
            info=gen(raw);n,h,g,v=info;k=len(g);assert 0<k<=11
            even=not any(y.bit_count()%2 for y in g);truth=brute(g)
            words=[];x=0
            for i in range(1,1<<k):x^=g[(i&-i).bit_length()-1];words.append(x)
            sets=[1<<j for j in range(m)];cmd=[];meta=[]
            for _ in range(47):
                size=rng.choice([1,1,1,2,2,3])
                U=[];Q=[];E=[]
                occ=[0]*l
                for j in range(size):
                    u=rng.sample(range(n),rng.randint(max(2,k-2),min(k+6,n-1,21)))
                    if rng.random()<.30:
                        temp=rng.choice(h)
                        if 2<=temp.bit_count()<=20:u=[i for i in range(m)if temp>>i&1]
                    for i in u:occ[i//z]+=1
                    ev=not any(sum((x>>i)&1 for i in u)%2 for x in g)
                    q=rng.randint(1,min(4,len(u)))
                    if ev:q+=q&1
                    U.append(u);E.append(ev);Q.append(q)
                b=max(occ);W=(z*sum(Q)+b-1)//b
                if even:W+=W%2
                if W<m-2 and rng.random()<.22:W+=1+int(even)
                if W>m or b*W-z*sum(Q)>9:continue
                args=[z,W,size]
                for q,u in zip(Q,U):args.extend([q,len(u),*u])
                cmd.append(' '.join(map(str,args)));meta.append((W,b,Q,U,E))
            p=subprocess.run(['build/orbitcheck',str(path)],input='\n'.join(cmd)+'\n',text=True,capture_output=True,timeout=60)
            assert not p.returncode,(p.stderr,p.stdout[-100:])
            assert len(p.stdout.splitlines())==len(meta)
            for line,(W,b,Q,U,E)in zip(p.stdout.splitlines(),meta):
                if line=='-':continue
                gap,d,rk,parity,patterns,N,A,C,*out=map(int,line.split())
                win=dict(w=W,b=b,sets=[(q,None,ev,[j+1 for j in u])for u,ev,q in zip(U,E,Q)],orbit=(z,gap,d,rk,parity,patterns),image=(N,A,C,0,0))
                _,(P,rhs,costs,par,allow)=verify(info,win)
                masks=[sum(1<<j for j in u)for u in U];oracle=set();found=set()
                for x in words:
                    ok=any((x&M).bit_count()<q for M,q in zip(masks,Q))
                    a=[(x&M).bit_count()for M,ev in zip(masks,E)if not ev]
                    ds=[b-sum(1 for u in U for j in u if j//z==i)for i in range(l)]
                    R=[]
                    for M,ev,q in zip(masks,E,Q):
                        if not ev:R.extend([((x&rotate(M,m,z,j)).bit_count()-q)%2 for j in range(z)])
                    for i,delta in enumerate(ds):
                        if delta:R.extend([(x>>j)&1 for j in range(z*i,z*(i+1))])
                    price=sum(costs[j//z]for j,i in enumerate(R)if i)
                    assert len(R)==d
                    if price<=gap and (par<0 or price%2==par) and (not any(R)or R.index(1)%z==0):oracle.add(x)
                    if ok:found.add(x)
                assert len(out)==len(set(out)) and set(out)==oracle
                found.update(out)
                for x in words:
                    if x.bit_count()<=W:
                        assert any(rotate(x,m,z,j)in found for j in range(z))
                        tot['covered_words']+=1
                seen[len(U),parity]+=1;tot['trials']+=1;tot['words']+=len(words);tot['anchored_patterns']+=patterns;tot['lifts']+=C
            for mode in ('orbrequired','onlyslack','orbfull'):
                p=subprocess.run(['build/roof',str(path),mode,'712052','3','0','6','0'],capture_output=True,text=True,timeout=5)
                assert p.returncode==0,(mode,path,p.stdout[-300:],p.stderr)
                result=roofaudit.parse(p.stdout)
                roofaudit.validate_case(info,result,mode,truth,3)
                assert result['status']=='exact' and truth[0]==result['d']
                tot['solved']+=1;tot['cyclic_windows']+=sum('orbit'in u for u in result['windows'])
                tot['image_passes']+=sum('image'in u for u in result['windows'])
                tot['boundary_cases']+=sum('orbit'in u and u['orbit'][1]==0 for u in result['windows'])
    print('oracle test',num,dict(tot),dict(seen))
if __name__=='__main__':test(int(sys.argv[1])if len(sys.argv)>1 else 84)
