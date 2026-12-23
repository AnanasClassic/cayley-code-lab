"""Closed-form estimates for random binary codes. Standard Python >= 3.10."""
from math import log2, comb, expm1, log1p
def h(x):
    if x==0 or x==1: return 0.
    assert 0<x<1, x
    return -x*log2(x)-(1-x)*log2(1-x)
def solve(f,y,a,b):
    # monotone on this interval
    upwards=f(a)<f(b)
    assert min(f(a),f(b))<=y<=max(f(a),f(b))
    for _ in range(80):
        x=(a+b)/2
        if (f(x)<y)==upwards:a=x
        else:b=x
    assert abs(f(x)-y)<1e-11
    return x
def ih(y):return solve(h,y,0,.5)
def dense(R):
    a=1-R
    return a*(1-h(ih(a)/a))
def specified(R,w):
    a=1-R
    return h(w)-a*h(w/a)
def many(R,w):
    a=1-R
    assert (ih(a)-1e-13)<=w<=a/2
    return a*(1-h(w/a))
def main():
    d=ih(.5)
    print('GV .5',d,'E0',dense(.5),'minus 0.005',dense(.5)-.005)
    for a,b in ((.0001,.45),(.5,.99999)):
        R=solve(dense,.005,a,b)
        print('GV rate %.12f   relative distance %.12f   exponent %.12f'%(R,ih(1-R),dense(R)))
        assert abs(specified(R,ih(1-R))-.005)<1e-11
    low=solve(lambda x: specified(.5,x),.005,0,d)
    high=.5*ih(.99)
    print('single unusually light word .5',low, 'log2 expected count /n',h(low)-.5)
    print('multiple targets .5',high,'log2 expected count /n',h(high)-.5)
    assert abs(many(.5,high)-.005)<1e-12
    print('w/n, exponent for a single support, count exponent, exponent any word')
    for w in [d,.18,.20,.215,.218,.22,high,.23,.25]:
        v=many(.5,w)
        print('%.10f %.10f %.10f %.10f'%(w,specified(.5,w),h(w)-.5,v))
        assert abs(v-specified(.5,w)+h(w)-.5)<1e-11
    print('n w GV*n exponent asymptotic-factor')
    for n,w in [(4080,876),(4080,900),(4096,903),(4096,904)]:
        r=n//2
        p=sum(comb(r,i) for i in range(w))/2**r
        print(n,w,round(d*n,4),round(many(.5,w/n),9),round(2**(.005*n),2))
        print('  conditional on invertible, averaged over H: one column, any of k columns',p,-expm1(r*log1p(-p)))
    print('constant rate for high threshold 900/4080',many(.5,900/4080))
    print('0.005n leading factor at 4096',2**(.005*4096))
    print('2*GV',2*d,'exponent',many(.5,2*d),'high/GV',high/d)
    print('4080 j0',next(j for j in range(2041) if comb(4080,j)>=2**2040))
    print('4080 one-column ratio w=900 / w=876',sum(comb(2040,i) for i in range(900))/sum(comb(2040,i) for i in range(876)))
if __name__=='__main__':main()
