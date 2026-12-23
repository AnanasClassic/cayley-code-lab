from functools import lru_cache
import itertools,collections,math,json,gzip,sys
from math import comb
from pathlib import Path
from blocklib import range_cost
from panostats import write
@lru_cache(maxsize=90000)
def parts(m,t,a,b):
    M=m-t;d=b-a
    if a==0:return comb(M+b,b),0
    if b==t:return 0,comb(M+t-a,t-a)
    L=R=0;j=M
    for i in range(M+1):
        A=comb(i+a,a)
        while j>=i and A>comb(M-j+t-b,t-b):j-=1
        if j<i:break
        L+=A*comb(j-i+d-1,d-1)
    j=0
    for i in reversed(range(M+1)):
        B=comb(M-i+t-b,t-b)
        while j<=i and comb(j+a,a)<=B:j+=1
        if j>i:break
        R+=B*comb(i-j+d-1,d-1)
    return L,R
def weight(m,t,T):
    P=(0,*T,t)
    return sum(sum(parts(m,t,a,b))for a,b in zip(P,P[1:]))
@lru_cache(maxsize=4000)
def opt(m,t,k,adjacent=False,limits=False):
    best=10**100;chosen=()
    for q in range(1,min(t,k+1)):
        for T in (itertools.combinations(range(1,t),q)if not adjacent else (tuple(range(a,a+q))for a in range(1,t-q+1))):
            if limits and (min(T)<t-8 or max(T)>8):continue
            val=weight(m,t,T)
            if val>=best:continue
            if limits:
                pts=(0,*T,t)
                E=[parts(m,t,a,b)for a,b in zip(pts,pts[1:])]
                if max(min(x[0],y[1]) for x,y in zip(E,E[1:]))>5000000:continue
            best=val;chosen=T
    return (best,chosen)if chosen else (None,None)
def qa():
    n=0
    for m in range(2,26):
        for t in range(2,m+1):
            for a in range(t):
                for b in range(a+1,t+1):
                    if a or b<t:
                        assert sum(parts(m,t,a,b))==range_cost(m,t,a,b),(m,t,a,b);n+=1
    print('independent block counts',n)
def examine(label):
    root=Path('results',label);C=collections.defaultdict(collections.Counter)
    count=0
    for f in sorted(root.glob('*.json.gz')):
        u=json.load(gzip.open(f));sec=json.load(open(root/'plan.json'))['seconds']if not count else sec;count+=1
        a,b=[u['records'][key]for key in('pair','pairThree')]
        if any(s['status']!='exact'or s['wall']>sec for s in (a,b)):continue
        for w,v in zip(a['windows'],b['windows'],strict=True):
            for s,l in zip(w['steps'],v['steps'],strict=True):
                j,t=s[:2]
                if t<5 or s[5]:continue
                key=(len(w['sets'][j][3]),t)
                C[key].update(num=1,pair=sum(s[6:8]),three=sum(l[6:8]))
    rows=[]
    for (m,t),data in sorted(C.items(),key=lambda z:(z[0][1],z[0][0])):
        n=data['num'];V=weight(m,t,range(1,t))
        assert m>=2*t and n*V<=data['pair']
        row=dict(m=m,t=t,**data,V=n*V)
        for k in (2,3,4):
            for h,bounded,adj in [('opt',False,False),('adj',False,True),('cap',True,True)]:
                w,J=opt(m,t,k,adj,bounded)
                row[h+str(k)]=n*w if w else None
                row[h+'J'+str(k)]=','.join(map(str,J or []))
                if w:assert w>=V
        rows.append(row)
    write(label+'-optimum',rows)
    for t in [0,*sorted(set(t for m,t in C))]:
        a=[r for r in rows if not t or r['t']==t];keys=['num','V','pair','three','opt3','adj3','cap3','opt4','cap4']
        sums=[sum(s[k]or 0 for s in a) if all(s[k]is not None for s in a)else None for k in keys]
        print(t,len(a),*sums,'strict gains',sum(v['num']for v in a if v['adj3']!=v['opt3']),'caps',sum(v['num']for v in a if v['cap3']is None))
if __name__=='__main__':
    qa()
    for l in sys.argv[1:]or ['twinhold','orbitrep']:examine(l)
