"""Independent exact expectations for the simulations in tablelaw.cpp."""
from math import comb,exp,sqrt,factorial
from pathlib import Path
from blendmean import expected,g,loads
from sys import argv
def audit(path):
    lines=Path(path).read_text().strip().splitlines();assert len(lines)==7
    z=2.70
    print('L h w mu observed 1-exp(-mu) hit_rate lo hi KPq expected_T observed_T std_Lambda predicted_cond hist_tv')
    for s in lines:
        r=s.split()
        L,h,w,R,t,u,v,v2=map(int,r[:8])
        c,c2,sp=map(float,r[8:11])
        C=list(map(int,r[11:]));assert len(C)==13 and sum(C)==R and min(C)>=0
        if C[-1]==0:
            assert sum(i*x for i,x in enumerate(C))==v and sum(i*i*x for i,x in enumerate(C))==v2
        B=1<<h
        assert t<=R*min(8*B,comb(L,2)) and u<=R*(L-1) and u<=t
        a,b=loads(L,h,8);y=float(expected(64,L,L,h,8,2,6,w,16))
        kpq=16*g(64,h,16,6,w-2,0)/2**(64-h)
        probs=[exp(-y)*y**j/factorial(j)for j in range(12)]
        probs.append(1-sum(probs))
        tv=sum(abs(x/R-p)for x,p in zip(C,probs))/2
        hit=1-C[0]/R
        center=(hit+z*z/(2*R))/(1+z*z/R)
        spread=z*sqrt(hit*(1-hit)/R+z*z/(4*R*R))/(1+z*z/R)
        print(L,h,w,*['%.6f'%x for x in (y,v/R,1-exp(-y),hit,center-spread,center+spread,kpq,a,t/R,sqrt(c2/R-(c/R)**2),sp/R,tv)])
if __name__=='__main__':audit(argv[1]if len(argv)>1 else 'logs/tablelaw.log')
