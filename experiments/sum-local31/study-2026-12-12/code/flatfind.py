from flatentropy import *
from random import Random
def screen():
    rng=Random(471992069)
    for p,reps in [(3,420),(4,380),(5,30)]:
        V=list(range(1,1<<p))
        best=-1.e6;bad=0;good=0
        for i in range(reps):
            a=sorted([1<<j for j in range(p)]+rng.sample([v for v in V if v.bit_count()>1],rng.randrange(1,len(V)-p+1)))
            cols=a+rng.choices(a,k=rng.choice([0,2,3,7,10]))
            R=rng.choice([.2,.35,.5,.65,.8])
            P=law(p,cols,R);C=tuple(a)
            Q=flats(p,C,False)
            v=evaluate(P,Q,primal=False)
            F=flats(p)
            gaps=np.log2(F[0]@v['z'])-F[1]*v['mu'];test=max(gaps)
            if test<1.e-6:good+=1;continue
            bad+=1
            if test>best:
                best=test
                broad=evaluate(P,F)
                print('new',i,p,cols,R,'violation',test,'on',F[2][np.argmax(gaps)],'potential gain',broad['lo']-v['ub'],'err',broad['gap'])
                if broad['lo']-v['ub']>1.e-6:
                    print('separation',cols,'exp',broad['exp'])
                    cs=evaluate(P,flats(p,C,True))
                    print('coo',cs['exp'],cs['gap'])
                    break
        print(p,'n',i+1,'clear',good,'violations',bad)
if __name__=='__main__':screen()
