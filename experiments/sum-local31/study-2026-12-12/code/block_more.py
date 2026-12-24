from ordered_lp import *
from blocklib import optimum
def tryone(m,t,a,b,to=60):
    idx,cost,con=model(m,t,a,b)
    result,grid=optimum(m,t,a,b)
    r=milp(cost,integrality=0,bounds=Bounds(0,1),constraints=con,options={'time_limit':to})
    frac=-1 if not r.success else int(np.sum(abs(r.x-np.rint(r.x))>1e-5))
    print(m,t,a,b,round(r.fun,6)if r.success else -1,result,frac,' '.join(map(str,grid)),flush=True)
    if r.success and r.fun+1e-5<result:
        h=milp(cost,integrality=np.array([int(c>0)for c in cost]),bounds=Bounds(0,1),constraints=con,options={'mip_rel_gap':0.,'time_limit':to})
        print('CE',m,t,a,b,r.fun,result,h.fun,h.success,flush=True)
if __name__=='__main__':
    for m in range(9,16):
        for t in range(m-2,max(2,m//2-2),-1):
            if m>14 and comb(m,t)>4000:continue
            for a,b in ([(1,1),(3,2),(17,11),(8,7),(9,5),(5,2),(3,1)]if m<=12 else [(1,1),(4,3)]):
                tryone(m,t,a,b,30)
