"""Independent finite tests for the anytime rank rule and adverse interruption."""
from itertools import product
from math import comb
from fractions import Fraction as F
from random import Random
from flatprefix import lattice,points,rank
from assure import Evidence,SCALE,chance,advance,stop
def all_masks(n,m):return [z for z in range(1<<n) if z.bit_count()==m]
def one_step():
    runs=eq=abort=samples=levels=0
    for n in range(1,6):
        spaces=sum(lattice(n)[0],[])
        for m in range(1+n):
            masks=all_masks(n,m);assert len(masks)==comb(n,m)
            for d in range(1,n+1):
                for a in range(min(4,m)+1):
                    p=chance(n,d,m,a);b=p.numerator;c=p.denominator
                    assert F(sum((z&((1<<d)-1)).bit_count()<=a for z in masks),len(masks))==p
                    for W in spaces:
                        V=[x for x in points(W^1)if x.bit_count()<=d];s=rank(V)
                        if not s:continue
                        obs=[[x for x in V if (z&x).bit_count()<=a]for z in masks]
                        for S in spaces if n<5 else (1,):
                            if S&~W:continue
                            old=[x for x in points(S^1)if x.bit_count()<=d];r=rank(old)
                            if r==s or 1<<r!=S.bit_count():continue
                            gap=s-r;g=[s-rank(old+t)for t in obs]
                            runs+=1;samples+=len(g)
                            assert sum(g)*c<=(c-b)*gap*len(g)
                            eq+=sum(g)*c==(c-b)*gap*len(g)
                            # At stake 4/5 an adversary chooses whether to abort
                            # after seeing the entire mask. No partial hits credited.
                            assert sum(max(gap,5*q)for q in g)*c<=(5*c-4*b)*gap*len(g)
                            if min(g)*5<gap<max(g)*5:abort+=1
                            # Arbitrary pilot profile made from the same old rows.
                            if n<=4:
                                tot=sum(rank(x for x in V if x.bit_count()<=h)-rank(x for x in old if x.bit_count()<=h)for h in range(1,d+1))
                                g2=[sum(rank(x for x in V if x.bit_count()<=h)-rank(x for x in old+t if x.bit_count()<=h)for h in range(1,d+1))for t in obs]
                                assert sum(max(tot,5*q)for q in g2)*c<=(5*c-4*b)*tot*len(g2);levels+=1
        print('one-step',n,'cases',runs,'masks',samples,'equal',eq,'adverse',abort,'profiles',levels,flush=True)
def sharp():
    tests=paths=0
    for n in range(2,10):
        for s in range(1,n+1):
            for r in range(s):
                for t in range(1,5):
                    a=F(s-r,n**t)
                    wrong=0
                    for path in product(range(n),repeat=t):
                        missing=(1<<s)-(1<<r)
                        for i,q in enumerate(path,1):
                            missing&=1<<q
                            if missing and F(s-r-missing.bit_count()+1,n**i)<=a:
                                wrong+=1;break
                        paths+=1
                    assert wrong==s-r and F(wrong,n**t)==a
                    if a<1:
                        e=Evidence(n,s,1,r,r,alpha=a,stake=F(1)).initial(1 if r else n+1)
                        for _ in range(t):e.update(1,0,True,s-1,s-1,1 if s>1 else n+1)
                        # Rounding on the upper side may delay an exact tie.
                        assert e.first is None or e.first==t
                        if n&(n-1)==0:assert e.first==t
                    tests+=1
    print('sharp parameters',tests,'paths',paths)
def adaptive():
    # Path probability is a product of the current mask probabilities.
    # A decision to abort can depend on seeing every potential hit.
    trials=paths=failures=0;worst=F(0);adverse=discarded=F(0)
    rng=Random(8176131)
    for n in (3,4,5):
        spaces=sum(lattice(n)[0],[])[1:]
        for W in rng.sample(spaces,min(len(spaces),40)):
            for D in (2,3):
                V=[x for x in points(W^1)if x.bit_count()<=D];s=rank(V)
                if not s:continue
                for alpha in (F(1,5),F(1,2)):
                    def walk(old,t,q):
                        nonlocal paths
                        paths+=1;r=rank(old)
                        if r==s:return F(0)
                        if q*(r+1)<=alpha:return F(1)
                        if t==4:return F(0)
                        m=1+(2*t+r)%(n-1);a=min(D-1,m-1,(t+r)%2)
                        stake=F(3,4)if r%2 else F(7,8)
                        p=chance(n,D,m,a);masks=all_masks(n,m);err=F(0)
                        for z in masks:
                            new=old+[x for x in V if (x&z).bit_count()<=a]
                            abort=(rank(new)==s and (z+t)%3==0)
                            risk=q*(1-stake*p)/(1-stake*abort)
                            err+=walk(old if abort else new,t+1,risk)
                        return err/len(masks)
                    err=walk([],0,F(1));assert err<=alpha
                    worst=max(worst,err/alpha);trials+=1;failures+=int(err>0)
    # A single true short direction among two coordinates. Abort exactly
    # when it would be seen. Discarding all aborted rounds fails.
    for maskseq in product((0,1),repeat=8):
        risk=SCALE;unpaid=SCALE
        for z in maskseq:
            risk=advance(risk,F(1,2),F(3,4),z==0)
            if not z:unpaid=advance(unpaid,F(1,2),F(1),True)
            if stop(risk,F(1,4)):adverse+=F(1,256);break
        if sum(1-x for x in maskseq)>=2:discarded+=F(1,256)
    print('adaptive schedules',trials,'nodes',paths,'positive',failures,'max ratio',worst)
    print('adverse example eight trials alpha=1/4 risk',adverse,'if discarding failures',discarded)
    assert adverse<=F(1,4)<discarded
def rounding():
    rng=Random(309917);ct=0
    for i in range(500):
        p=F(1);state=SCALE
        for t in range(35):
            n=rng.randint(10,84);z=chance(n,rng.randint(1,n),rng.randint(2,n),rng.randrange(5))
            l=F(rng.randint(2,19),20);ok=rng.random()<.9
            p=p*(1-l*z)/(1-l*(not ok)) if not(ok and z==1)else F(0)
            state=advance(state,z,l,ok);assert F(state,SCALE)>=p;ct+=1
    print('outward rounding',ct)
if __name__=="__main__":one_step();sharp();adaptive();rounding()
