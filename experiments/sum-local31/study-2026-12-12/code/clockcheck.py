"""Independent exact control on every case selected for dynamic programming."""
from pathlib import Path
from statistics import mean
import json,csv,math,itertools,random,sys
from collections import Counter
import parityjoin as j,clockcases as c,passcheck as pc
from flatdistance import total_xor,ones

def check_small():
    rng=random.Random(4924180)
    tested=checked=readings=0
    for n in range(1,14):
        for run in range(24):
            H=[list(ones(rng.randrange(1<<n)))for _ in range(rng.randint(0,n+3))]
            k,d=pc.brute(n,H)
            for lim in (1,0):
                r=j.solve(n,H,rank=5,maximum=n,limit=lim)
                assert r['k']==k
                if k:
                    assert r['lower']<=d<=r['weight'] and (lim or r['exact'])
                    checked+=r['exact']
                tested+=1
    for spec in ([],[2],[3,4],[4,2,2],[5,4,3]):
        n=sum(spec)+3;groups=[];i=0
        for g in spec:groups.append(list(range(i,i+g)));i+=g
        H=[list(ones(rng.randrange(1<<n)))for _ in range(5)]
        T=j.Layers(n,H,groups)
        for t in range(n+1):
            W=list(T.layer(t))
            assert len(W)==T.cost(t)==len(set(x for x,y in W))
            for x,y in W:
                assert x.bit_count()==t and y==total_xor(T.cols[r]for r in ones(x))
                assert not any(sum((x>>a)&1 for a in b)%2 for b in groups)
                readings+=1
            if t:
                a,b=j.radii(t)
                assert a+b==t and (a%2==0 or b%2==0)
                for k in range(t//2+1):
                    assert a//2+b//2>=k
    print('tiny',tested,'matched exact',checked,'layer assignments',readings)
def ref(output=None):
    rows=list(csv.DictReader(open('tables/clock-cases.csv')))
    dp={(int(v['seed']),v['method']):v for v in rows if v['weight']}
    out=[]
    for seed,p,B,s,L,regime in c.schedule():
        if (seed,'guided')not in dp:continue
        n,H,blocks,T=c.make(seed,p,B,s,L)
        r=j.solve(n,H,limit=0,maximum=9)
        assert r['exact']and r['groups']==B and r['additional']==L
        d=r['weight']
        item=dict(seed=seed,p=p,B=B,n=n,**{v:r[v]for v in ('listed','stored','row_bound','weight')},support=' '.join(map(str,r['support'])))
        for tag in ('initial','i2','reverse','guided','rotations'):
            v=dp[seed,tag];S={int(y)-1 for y in v['support'].split()}
            assert int(v['lower'])<=d<=int(v['weight'])==len(S)
            assert all(not sum(i in S for i in w)%2 for w in H)
            item[tag]=int(v['weight'])-d
        out.append(item)
    assert len(out)==144
    print('reference',len(out),'exact counts',sorted(Counter(v['weight']for v in out).items()),
          'total listed',sum(v['listed']for v in out),'peak stored',max(v['stored']for v in out))
    if output:c.write(out,output)
    return rows,dp,out
def compare(name,dp,pairs,hit=False):
    a=0;b=0
    for s in pairs:
        y=(dp[s,'guided'],dp[s,name])
        if hit:z=pairs[s]['guided']==0;w=pairs[s][name]==0
        else:z=int(y[0]['exact']);w=int(y[1]['exact'])
        if z>w:a+=1
        if w>z:b+=1
    n=a+b
    p=min(1.,2*sum(math.comb(n,i)for i in range(min(a,b)+1))/(1<<n))
    return a,b,p
def report(rows,dp,out):
    N=len(list(c.schedule()))
    for name in ('initial','i2','reverse','guided','rotations','i3','i4','i5','i6'):
        Z=[v for v in rows if v['method']==name];assert len(Z)==N
        print(name,'recovered',sum(v['missed']=='0'for v in Z),N,'mean missed',round(mean(int(v['missed'])for v in Z),3))
    pairs={v['seed']:v for v in out}
    for name in ('initial','i2','reverse','guided','rotations'):
        Z=[dp[s,name]for s in pairs]
        print(name,'cert',sum(int(v['exact'])for v in Z),'hit',sum(not r[name]for r in out),'mean',
              round(mean(int(v['weight'])for v in Z),5),'transitions',sum(int(v['transitions'])for v in Z))
    for j in ('i2','reverse'):print('guided vs',j,*compare(j,dp,pairs))
    for g in ('tail','checks','both'):
        for p in (3,4,6):
            sub=[v for v in rows if v['regime']==g and int(v['p'])==p and int(v['B'])==160]
            print(g,p,'extra bits per block',*[round(mean(int(v['added'])for v in sub if v['method']==k)/160,6)for k in ('initial','i2','reverse','guided','rotations')])
if __name__=='__main__':
    check_small()
    report(*ref(*sys.argv[1:]))

