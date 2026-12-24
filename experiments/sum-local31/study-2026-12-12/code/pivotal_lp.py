from ordered_lp import *
from blocklib import optimum
def optimize(m,t,a=1,b=1):
    idx={};cost=[];rows=[];cols=[]
    def variable(key,val):
        if key not in idx:idx[key]=len(idx);cost.append(val)
        return idx[key]
    for s,S in enumerate(combinations(range(m),t)):
        for j in range(1,t):
            x=variable(('l',S[:j]),a)
            y=variable(('r',S[j:]),b)
            rows.extend(range(s*t,s*t+t));cols.extend([x]*j+[y]*(t-j))
    A=coo_matrix((np.ones(len(rows)),(rows,cols)),shape=(comb(m,t)*t,len(cost))).tocsc()
    p=milp(cost,integrality=0,bounds=Bounds(0,1),constraints=LinearConstraint(A,1,np.inf),options={'time_limit':15})
    val,cuts=optimum(m,t,a,b)
    if not p.success or abs(p.fun-val)>1e-5:
        q=milp(cost,integrality=1,bounds=Bounds(0,1),constraints=LinearConstraint(A,1,np.inf),options={'time_limit':15})
        print(m,t,a,b,'differ',p.fun,q.fun,val,cuts,flush=True)
if __name__=='__main__':
    for m in range(2,14):
        for t in range(2,m+1):
            for a,b in ([(1,1),(2,1),(3,2)]if m<11 else [(1,1)]):optimize(m,t,a,b)
        print('ok',m,flush=True)
