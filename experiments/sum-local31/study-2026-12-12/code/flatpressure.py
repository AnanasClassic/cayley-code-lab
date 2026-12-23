from flatentropy import *
from random import Random
def tryone(P,p,C,mu):
    M,D,res=flats(p,tuple(C),False)
    # Fix dual dimension price. Concave objective and linear constraints.
    v=2.**(mu*D)
    q=1<<p
    def cons(z):return v-M@z
    start=P.copy()/P[0]
    x=minimize(lambda z:-(P@np.log(z)),start,jac=lambda z:-P/z,method='SLSQP',
        bounds=[(1.e-14,4.)]*q,constraints=[dict(type='ineq',fun=cons,jac=lambda z:-M)],
        options=dict(maxiter=120,ftol=1.e-13))
    z=x.x
    F=flats(p);excess=(F[0]@z)*2.**(-mu*F[1])-1
    # Certify optimality for the restricted problem by the nonnegative multipliers.
    active=cons(z)<2.e-6
    mm=M[active]*z
    r,err=nnls(mm.T,P,maxiter=3000)
    return max(excess),F[2][np.argmax(excess)],min(cons(z)),err,z
def sweep():
    rng=Random(9292320)
    for p,reps in [(3,1000),(4,1600),(5,175)]:
        V=list(range(1,1<<p))
        best=-1.;bad=0;good=0
        for i in range(reps):
            a=sorted([1<<j for j in range(p)]+rng.sample([v for v in V if v.bit_count()>1],rng.randrange(1,len(V)-p+1)))
            cols=a+rng.choices(a,k=rng.choice([0,2,3,7,10]))
            l=rng.uniform(.25,6.)*p/len(cols);P=np.exp2(-weights(p,cols)*l);P/=P.sum()
            mu=rng.uniform(.01,.98)
            if P.min()<.00001:continue
            v=tryone(P,p,a,mu)
            if v[0]<5.e-5:good+=1;continue
            bad+=1
            if v[0]>best:
                best=v[0]
                print('new',i,p,cols,l,mu,'violation',v[0],'on',v[1],'min',v[2],'err',v[3])
                if v[3]<5e-7 and v[0]>.0001:print(v[4]);break
        print(p,'n',i+1,'clear',good,'violations',bad)
if __name__=="__main__":sweep()
