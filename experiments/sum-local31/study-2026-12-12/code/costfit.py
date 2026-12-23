"""Positive calibrated additive prices. No test matrices appear in the data."""
from pathlib import Path
import math,statistics,collections
from math import comb
from joinprice import valid,rows
import numpy as np
from scipy.optimize import nnls
def samples():
    groups=collections.defaultdict(list);cases=rows();seen=set()
    for path in sorted(Path('results/joinprice').glob('*.trace')):
        for line in path.read_text().splitlines():
            i,j,h,B,Q,enc,mat,best,time,reps=line.split()
            i,j,h,B,Q,enc,mat,best,reps=map(int,(i,j,h,B,Q,enc,mat,best,reps))
            assert 0<=j<3 and h in (0,1) and (i,j,h)not in seen
            seen.add((i,j,h));key,m,c,p,q,l,r,d=cases[i]; assert key==i
            assert B==comb(l,p)and Q==comb(r,q)and 0<=mat<=enc and 0<best<=m+64*d+1 and reps>0
            groups[i,h].append((float(time)*1e9/reps,enc,mat,best))
    assert len(seen)==6*len(cases)
    for i,m,c,p,q,l,r,d in cases:
        for h in range(2):
            z=groups[i,h]
            assert len(z)==3 and len(set(y[1:]for y in z))==1 and z[0][2:]==groups[i,1-h][0][2:]
            yield (i,h,c,d,p,q,comb(l,p),comb(r,q),valid(m,p,q,l,r),z[0][1],z[0][2],statistics.median(v[0]for v in z))
# Groups of nonnegative contributions. Conditional on table size class e
# and kernel h, the surface is affine in B, Q and compatible cross pairs.
def design(c,d,p,q,e,h):
    bits=min(c,max(c-(64-p*8) if h else 0,e+2))
    load=e-c
    high=c>bits
    return [
        [(1.,'1.'),(2.**bits,'K'),(2.**bits*(bits>=18),'K*(b>=18)')],
        [(1.,'1.'),(d==2,'d==2'),(p<=2,'p<=2'),(p>=5,'p>=5'),
         (e>=15,'e>=15'),(e>=18,'e>=18'),(e>=20,'e>=20'),(bits>=14,'b>=14'),(bits>=16,'b>=16'),(bits>=18,'b>=18'),(bits>=20,'b>=20'),(bits>=22,'b>=22')],
        [(1.,'1.'),(d==2,'d==2'),(q<=2,'q<=2'),(q>=5,'q>=5'),(bits>=14,'b>=14'),(bits>=17,'b>=17'),(bits>=19,'b>=19'),(bits>=21,'b>=21'),(load>=0,'e>=c'),(load>=3,'e>=c+3'),(high,'b<c')],
        [(1.,'1.'),(d==2,'d==2'),(e>=14,'e>=14'),(e>=16,'e>=16'),(e>=18,'e>=18'),(e>=20,'e>=20'),(load<=3,'e<=c+3'),(load<=1,'e<=c+1'),(load<=-1,'e<c'),(load<=-3,'e<=c-3')],
        [(1.,'1.'),(d==2,'d==2'),(e>=14,'e>=14'),(e>=17,'e>=17'),(e>=20,'e>=20')]]
def feature(x):
    i,h,c,d,p,q,B,Q,N,C,Z,T=x
    e=B.bit_length()-1
    bits=min(c,max(c-(64-p*8)if h else 0,e+2))
    return [v*z for v,g in zip([1.,B,Q,N/2**c,N*(2.**-bits-2.**-c)],design(c,d,p,q,e,h))for z,_ in g]
def fit(X,Y):
    V=X/Y[:,None];weight=np.ones(len(X))
    for _ in range(6):
        w,r=nnls(V*weight[:,None],weight,maxiter=3000)
        err=V@w-1
        weight=1/np.sqrt(1+(err/.26)**2)
    return w
def export(w,h):
    a=iter(w);out=[]
    for group in design(1,1,1,1,1,h):
        terms=[]
        for _,s in group:
            y=next(a)
            if y:terms.append(f'{y:.12g}*({s})')
        out.append(' + '.join(terms) or '0.')
    assert next(a,None)is None
    return 'return {'+',\n        '.join(out[:3]+[f'({out[3]}+lifts)*rho + ({out[4]})*false_rate'])+'};'
def main():
    data=list(samples());print('calibration',len(data),'cells',sum(x[6]+x[7]for x in data),'records')
    W=[];est=[];actual=[]
    for h in range(2):
        s=[x for x in data if x[1]==h];X=np.array([feature(y)for y in s],dtype=float);Y=np.array([x[-1]for x in s]);tr=np.arange(len(Y))%5!=0
        pred=X[~tr]@fit(X[tr],Y[tr]);est.append(pred);actual.append(Y[~tr]);dev=abs(np.log(pred/Y[~tr]))
        print('hist',h,'median abs log,90%,95%,99%',np.quantile(dev,[.5,.9,.95,.99]),'pred/sum',pred.sum()/Y[~tr].sum())
        w=fit(X,Y);W.append(export(w,h))
    est=np.asarray(est);actual=np.asarray(actual)
    best=actual.min(0);got=np.take_along_axis(actual,est.argmin(0)[None,:],axis=0)[0]
    for v in [*actual,got,best]:
        print('median/sum regret',np.median(v/best),v.sum()/best.sum(),np.exp(np.mean(np.log(v/best))),sum(v==best),'of',len(v))
    Path('tariff.inc').write_text("""// Fitted by costfit.py from joinprice.cpp. All coefficients in ns.
inline Tariff tariff(int c,int d,int p,int q,int tail,int h,int e,double rho){
    int b=min(c,max(h?c-(64-p*8):0,e+2));
    double K=double(1u<<b),lifts=1.6*double((1u<<tail)-1);
    double false_rate=1./K-1./double(1u<<c);
    if(!h)"""+W[0]+"\n    "+W[1]+"\n}\n")
if __name__=='__main__':main()
