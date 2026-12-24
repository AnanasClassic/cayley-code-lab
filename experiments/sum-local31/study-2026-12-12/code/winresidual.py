"""Independent word-level check of residual cycle conditions and lower bounds."""
from wincover import *
from collections import Counter
def cycle(i,step):
    v=[]
    while i not in v:
        v.append(i)
        i=(i+step[i])%len(step)
    return tuple(sorted(v[v.index(i):]))
def local(x,s,l):
    return sum((x+x)[s:s+l])
def experiment():
    rng=random.Random(137125221)
    z=Counter()
    for trial in range(1250):
        n=rng.randrange(3,14);a=rng.randrange(2,min(6,n)+1)
        p=[0]+sorted(rng.sample(range(1,n),a-1))+[n]
        part=[y-x for x,y in zip(p,p[1:])]
        quota=[rng.randint(1,x)for x in part]
        W=sum(quota)
        step=[rng.randrange(1,a+1) for i in range(a)] if trial%3 else [rng.choice([h for h in range(1,a)if gcd(h,a)==1])]*a
        skip=[rng.randrange(part[(i+d-1)%a]) for i,d in enumerate(step)]
        cycles={cycle(i,step)for i in range(a)}
        z["multi"]+=len(cycles)>1
        z["designs"]+=1
        Q=[local(quota,i,b)for i,b in enumerate(step)]
        M=[local(part,i,b)-skip[i]for i,b in enumerate(step)]
        for x in product((0,1),repeat=n):
            w=sum(x)
            if w>W:continue
            u=[local(x,p[i],l)for i,l in enumerate(M)]
            z["supports"]+=1
            ok=[all(local(x,p[i],local(part,i,j))<=local(quota,i,j) for j in range(1,b)) for i,b in enumerate(step)]
            catches=[i for i in range(a)if ok[i] and u[i]<Q[i]]
            if w<W:
                assert any(u[i]*W<=w*Q[i]for i in catches)
            if catches:continue
            assert w==W
            z["residual"]+=1
            def fits(C):
                for i,j in zip(C,C[1:]+C[:1]):
                    d=(j-i)%a or a
                    if local(x,p[i],local(part,i,d))!=local(quota,i,d):return False
                    if local(x,(p[i]+M[i])%n,skip[i]):return False
                return True
            assert any(fits(C)for C in cycles)
            if len(cycles)==1 and len(next(iter(cycles)))==a:
                z["full"]+=1
                assert all(sum(x[l:r])==v for l,r,v in zip(p,p[1:],quota))
    print(dict(z))
if __name__=="__main__":experiment()
