"""Verify every logged affine equation using the original columns over GF(2)."""
from functools import reduce
from operator import xor
from collections import Counter
from coveraudit import rank
from imageaudit import cycle
def derive(v,level,j,lb,cols,k,even,mode):
    n=len(cols);W=v['w']
    if not (mode.endswith('Gate') or mode.endswith('Full')):return []
    q,s,ev,u=v['sets'][j];m=len(u)
    active=min(4,22-m+s+ev)
    if not active or lb!=W or level[j]<4 or s!=k or v['special']>=10:return []
    assert active>0
    used=[reduce(xor,(cols[i-1]for i in u),0)]
    rows=[]
    def add(J,kind,parity):
        g=reduce(xor,(cols[i]for i in J),0)
        if len(rows)<active and rank(used+[g])>rank(used):
            rows.append((kind,parity%2,g));used.append(g)
    if not even:add(range(n),-1,W)
    if not mode.endswith('Full')or v['special']==5:return rows
    z=v.get('orbit',[1])[0]
    D=v['b']*W-sum(level)*z
    assert D>=0
    load=Counter()
    for i,(_,_,_,a)in enumerate(v['sets']):
        for p in range(z):
            loc=[cycle(b-1,z,p)for b in a]
            load.update(loc)
            if D==0:add(loc,-2-(i*z+p),level[i])
    assert max(load.values())<=v['b']
    for p in range(n):
        if v['b']-load[p]>D:add([p],p+1,0)
    return rows
def pins(v,idx,cols):
    flat=v.get("pins",{}).get(str(idx),[0]);a=flat[0];n=len(cols);z=v.get('orbit',[1])[0]
    assert len(flat)==2*a+1
    R=[];target=0
    for i in range(a):
        u,w=flat[1+2*i:3+2*i]
        if u>0:g=cols[u-1]
        elif u==-1:g=reduce(xor,cols,0)
        else:
            h,p=divmod(-u-2,z)
            g=reduce(xor,(cols[cycle(x-1,z,p)]for x in v['sets'][h][3]),0)
        R.append(g);target|=w<<i
    return R,target
