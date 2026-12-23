from flatprefix import *
from sumlaw import all_prefixes
from prefixbounds import simple,cdf_bounds
from pathlib import Path
import csv
def demo():
    rows=[]
    # Same size and the same two marked ranks. Short circuits have different intersections with X.
    m=192;red=(1<<24)-1
    for g in (1,4,12,28):
        K=[1<<i for i in range(6)for _ in range(4)]+[1<<i for i in range(6)for _ in range(g)]+[0]*(168-g*6)
        assert len(K)==m
        t=172
        val=probability(K,red,t,4);naive=Fraction(sum(comb(24,j)*comb(168,20-j)for j in range(5)),comb(192,20))
        blocks=[([1]*(4+g),15)]*6+[([0],0)]*(168-6*g)
        assert Fraction(sum(all_prefixes(blocks,4,skip=t)),fact(m))==val
        p,q=simple(K,red,t,4)
        l,h=cdf_bounds(K,red,t,4)
        assert float(p)-1.e-10<=l<=float(val)+1.e-10 and float(val)-1.e-10<=h<=float(q)+1.e-10
        print('circuits',g,t,*['%.9g'%float(a) for a in (p,l,val,h,q,naive)],flush=True)
        rows.append(dict(panel='length',blocks=6,size=g+4,t=t,selected=0,v=24,cap=4,hit=float(val),q=val.numerator,d=val.denominator))
    # G columns with one dependence per local block. The marked set is a valid
    # local word (even wt in every circuit). Count paths not ruled out by the pins.
    for pattern in (1,2,3):
        R=[([1]*6,(1<<(pattern*2))-1)]*(12//pattern)+[([1]*6,0)]*(48-12//pattern)
        tab=all_prefixes(R,4,True)
        assert sum(tab[240])==0
        for t in (12,24,36,48,60,72,84,96,108,120,144,168,192,216,240):
            a=Fraction(sum(tab[t]),fact(288))
            naive=Fraction(sum(comb(24,j)*comb(264,t-j)for j in range(5)),comb(288,t))
            print('mark',pattern,t,'%.10g'%a,'%.10g'%naive,flush=True)
            rows.append(dict(panel='pin'+str(pattern),blocks=48,size=6,t=t,selected=1,v=24,cap=4,hit=float(a),q=a.numerator,d=a.denominator))
    Path('tables').mkdir(exist_ok=True)
    with open('tables/prefixdemo.csv','w')as f:
        writer=csv.DictWriter(f,fieldnames=rows[0]);writer.writeheader();writer.writerows(rows)
if __name__=='__main__':demo()
