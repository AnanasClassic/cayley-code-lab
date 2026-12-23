"""Independent check of arbitrary ordered library optima by LP and MIP."""
import csv,sys
from itertools import combinations
from math import comb
from cutlib import sizes,exact
from scipy.optimize import milp,Bounds,LinearConstraint
from scipy.sparse import coo_matrix
import numpy as np
def interval(m,t,a=1,b=1):
    # Optimization over the allowed interval of split ranks with closure only in the middle.
    M=m-t;cost=[sum(min(a*u,b*v)for u,v in (sizes(m,t,j,y)for y in range(M+1))) for j in range(1,t+1)]
    return min((a*comb(M+l,l)+b*comb(M+t-r+1,t-r+1)+sum(cost[l:r-1]),l,r)for l in range(1,t)for r in range(l+1,t+1))
def model(m,t,a=1,b=1):
    idx={};cost=[];rows=[];cols=[];values=[];rhs=[]
    def variable(key,val):
        if key not in idx:idx[key]=len(idx);cost.append(val)
        return idx[key]
    def row(vars,coef,limit):
        rows.extend([len(rhs)]*len(vars));cols.extend(vars);values.extend(coef);rhs.append(limit)
    for S in combinations(range(m),t):
        ys=[]
        for j in range(1,t):
            s=variable(('y',S,j),0);ys.append(s)
            for tag,v,wt in [('l',S[:j],a),('r',S[j:],b)]:
                x=variable((tag,v),wt)
                row([x,s],[1,-1],0)
        row(ys,[1]*len(ys),1)
    A=coo_matrix((np.array(values,dtype=np.float64),(rows,cols)),shape=(len(rhs),len(cost))).tocsc()
    return idx,cost,LinearConstraint(A,rhs,np.inf)
def solve(m,t,a=1,b=1):
    val,l,r=interval(m,t,a,b)
    idx,cost,con=model(m,t,a,b)
    def do(sense):
        return milp(cost,integrality=np.array([int(sense and c>0)for c in cost]),bounds=Bounds(0,1),constraints=con,options={'mip_rel_gap':0.,'time_limit':30})
    p=do(False)
    if p.status!=0:
        print('incomplete',m,t,p.message,flush=True)
        return
    frac=np.count_nonzero(abs(p.x-np.rint(p.x))>1e-4)
    ans=val
    if p.fun+1e-5<val:
        q=do(True);ans=None if q.status!=0 else round(q.fun)
    print(m,t,a,b,l,r,val,round(p.fun,4),frac,ans,flush=True)
    return [m,t,a,b,l,r,val,p.fun,frac,ans]
if __name__=='__main__':
    hi=int(sys.argv[1]);lo=int(sys.argv[2])if len(sys.argv)>2 else 2
    with open(f'tables/ordered-lp-{lo}-{hi}.csv','w',newline='')as f:
        w=csv.writer(f);w.writerow('m t alpha beta l r plan lp fractional optimum'.split())
        for m in range(lo,hi+1):
            for t in range(2,m+1):
                for a,b in ([(1,1),(2,1),(3,2)]if m<11 else [(1,1)]):
                    u=solve(m,t,a,b)
                    if u:w.writerow(u);f.flush()
