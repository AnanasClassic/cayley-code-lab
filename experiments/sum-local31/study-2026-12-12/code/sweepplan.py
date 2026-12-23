from functools import lru_cache
from joinpred import counts as reference, plans as references, MAX, dp
from math import comb
def counts(m,t,z):
    mode,p,h,l,*b=z
    if mode==21:
        q=t-p;r=m-l-1
        assert h>=1 and r+h<=256 and (p-1)*m<t*l<p*m and l>=p and r>=q and max(p,q)<=8
        n=(m+h-1)//h
        a=comb(r,q);d=comb(r-1,q-1)
        return a*n+d*(m-n),m*comb(l-1,p-1),a+(min(h,m)-1)*d
    return reference(m,t,(mode%10,p,h,l,*b))
@lru_cache(None)
def plans(m,t):
    opts=references(m,t)
    ans={}
    for key in ('fixed','faces','path','dp'):
        if key in opts:
            z=opts[key];ans[key]=z
            if key!='dp':ans['link-'+key]=(z[0]+10,*z[1:])
            ans['sweep-'+key]=(z[0]+20,*z[1:])
    if t<4 or m<=t:return ans
    alt=[];face=[]
    for p in range(max(1,t-8),min(8,t-1)+1):
        q=t-p
        for mode in ([3,4]if p>=2 else []):
            z=t-p+mode-2
            if z>=t or z>8:continue
            for b in range(p,m-z+1):
                par=(20+mode,p,b,0)
                a,probes,peak=counts(m,t,par)
                if peak<=MAX:face.append((a+probes,par))
        for l in range(p,m-q):
            if (p-1)*m<t*l<p*m:
                r=m-l-1;a=comb(r,q);d=comb(r-1,q-1)
                if a>MAX:continue
                h=min(256-r,m,1+(MAX-a)//d)
                if h<1:continue
                z=(21,p,h,l);a,b,c=counts(m,t,z)
                assert c<=MAX
                alt.append((a,b,c,z))
    if face:ans['sweep-face1']=min(face)[1]
    if alt:
        _,p,h,l=min((a+b,c,z)for a,b,c,z in alt)[-1]
        ans['roll']=(21,p,h,l)
        ans['roll-small']=(21,p,max(1,h//6),l)
    if 'anchor'in opts:ans['anchor']=opts['anchor']
    return ans
if __name__=='__main__':
    for m in [47,80,113]:
        for t in range(5,9):
            sets=plans(m,t)
            print(m,t,len(sets),[(k,z[:4],sum(counts(m,t,z)[:2]))for k,z in sets.items()if k in('fixed','path','faces','roll','roll-small')])
