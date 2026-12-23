from blockcheck import *
import csv
def census(m,t):
    # The gap before the root is maximal. The other t-1 gaps have sum m-t-g.
    # Count by inclusion-exclusion, without using the enumeration recursion.
    if t==1:return 1
    N=0
    for g in range(m-t+1):
        a=m-t-g
        N+=sum((-1)**i*comb(t-1,i)*comb(a-i*(g+1)+t-2,t-2)
             for i in range(1+min(t-1,a//(g+1))))
    return N
def longest(y,m):
    bits=[j for j in range(m)if y>>j&1]
    vec=[b-a-1 for a,b in zip(bits,bits[1:]+[bits[0]+m])]
    return bool(y&1) and m-bits[-1]-1==max(vec)
def canonical(y,m):return min(rotate(y,m,i)for i in range(m))
def audit(n):
    g,d=generator(n);k=len(g);l=n//k;u=NAMES[n][1]
    path=Path('inputs',f'kumar{n}.txt');h=gen(path.read_bytes())[1]
    assert list(map(int,Path('inputs',f'kumar{n}.base').read_text().split()))==[n,k,d]+[(g[0]>>j)&((1<<k)-1)for j in range(0,n,k)]
    r,reps,steps=verify(n,g,h,Path('logs',f'gsi{n}-first.log').read_text(),(2,1,3,1,1,0),(d,None))
    assert r['solved'] and r['num']==PREV.get(n,r['num'])
    raw=Path('logs',f'gsi{n}-gap.log').read_text()
    lines=[x.split()for x in raw.splitlines()]
    assert lines[-1][0]=='TOTAL'
    total,count,test=map(int,lines[-1][1:])
    plan=[(a,t,census(k,t))for a in range(l)for t in range(1,d//l+1)]
    assert [tuple(map(int,z[1:]))for z in lines if z[0]=='L']==plan and total==sum(q[-1]for q in plan)
    roots=[int(z[1])for z in lines if z[0]=='M']
    assert len(roots)==len(reps)==count and set(roots)==set(reps)and len(lines)==1+count+len(plan)
    actual=0;words=set()
    for key in roots:
        for y in {rotate(key,k,i)for i in range(k)}:
            x=lift(y,g)
            assert x.bit_count()==d and all(not ((x&v).bit_count()%2)for v in h)
            assert x not in words
            words.add(x)
            for i in range(0,n,k):
                s=(x>>i)&((1<<k)-1)
                if s.bit_count()<=d//l and longest(s,k):actual+=1
    assert actual==test and len(words)==r['num']
    # Combine cyclic classes using the published multiplier.
    seen=set();rows=[];short=[]
    for a in sorted(roots):
        if a in seen:continue
        v=a;cyclekeys=[]
        while v not in cyclekeys:
            assert v in roots and v not in seen;seen.add(v)
            cyclekeys.append(v)
            v=canonical(sum(1<<(i*u%k)for i in range(k)if v>>i&1),k)
        assert v==a
        idx=len(short)+1
        union=sum(reps[w][0]for w in cyclekeys)
        for key in cyclekeys:
            x=lift(key,g)
            rows.append(dict(n=n,k=k,d=d,orbit=idx,key=f'{key:x}',period=reps[key][0],word=f'{x:x}',
                         support=' '.join(str(i+1)for i in range(n)if x>>i&1)))
        short.append(dict(n=n,k=k,d=d,orbit=idx,key=f'{a:x}',u=u,cyclic=len(cyclekeys),length=union))
    assert seen==set(roots) and sum(z["length"]for z in short)==r['num']
    f=dict(n=n,k=k,d=d,word_count=len(words),rotation_count=len(reps),multiplier=u,affine_count=len(short),
           stair=r['work'],gap=total,gap_hits=test,published=PREV.get(n))
    print(f,short if len(short)<=5 else '',flush=True)
    return rows,short,f
def save(f,data):
    with open("tables/"+f+".csv","w")as s:
        w=csv.DictWriter(s,fieldnames=list(data[0]));w.writeheader();w.writerows(data)
def main():
    data=[];aff=[];tab=[]
    for n in NAMES:
        a,b,v=audit(n);data+=a;aff+=b;tab.append(v)
    save('kumar-rotations',data);save('kumar-affine',aff);save('kumar-results',tab)
if __name__=="__main__":main()
