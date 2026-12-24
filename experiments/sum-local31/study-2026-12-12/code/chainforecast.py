"""Fixed designs from combinatorial volumes only. No H read by this file."""
from packholdplan import FAMILIES
from tierforecast import cost
import chainsolve as c
import math,itertools,statistics,csv,sys
def one(f,B,r,opt,seed=0):
    spec=FAMILIES[f]
    sizes=[spec[i%len(spec)]for i in range(B)]if spec else []
    h=(0,r-r//2,r)[opt]
    free=h+(6*B if not spec else B if f=='with-free'else 0)
    n=free+sum(sizes);groups=[];k=0
    for z in sizes:
        groups.append(list(range(k,k+z)));k+=z
    return n,c.ic.arrange(groups,n)
def test(exe,dst,powers=(20,23)):
    allrows=[]
    M=['bits','pairs','whole','hybrid','balance']
    with open(dst,'w',newline='')as f:
        for B,r,opt,F in itertools.product((48,68),(39,43,47),range(3),FAMILIES):
            n,items=one(F,B,r,opt)
            maxd=cost(F,r,B,opt,23)[0]
            for D in (maxd-1,maxd):
                for P in powers:
                    row=dict(f=F,B=B,c=r,i=opt,D=D,last=int(D==maxd),power=P)
                    for m in M:
                        for k in ('','sorted-','peel-'):
                            x,res=c.binary(n,0,[0]*n,items,D,k+m,P,exe,1.e-10)
                            assert res['result']!='hit'
                            row[k+m]=res['planned']
                            row['targets']=res['targets']
                        assert row[m]>=row['sorted-'+m]>=row['peel-'+m]
                    if not allrows:w=csv.DictWriter(f,fieldnames=row);w.writeheader()
                    w.writerow(row);allrows.append(row)
                    if len(allrows)%100==0:print('prepared',len(allrows),flush=True)
    for P in powers:
        a=[v for v in allrows if v['power']==P and v['targets']]
        print(P,'layers',len(a),flush=True)
        for k in ('','sorted-','peel-'):
            print(k,*[round(statistics.mean(v[k+m]for v in a)/1e6,3)for m in M],
                  round(statistics.mean(min(v[k+m]for m in M)for v in a)/1e6,3))
        print('max planned gain',max((v['pairs']/v['peel-pairs'],v['f'],v['D'])for v in a))
if __name__=='__main__':test(*sys.argv[1:])
