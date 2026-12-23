from pathlib import Path
import math,csv,json,sys,subprocess
from math import comb
from statistics import median,geometric_mean
def d0(n,k):
    total=0
    for w in range(1,n+1):
        total+=comb(n,w)
        if ((1<<k)-1)*total>=(1<<n)-1:return w
def grid():
    for n in range(72,145,8):
        for k in range(math.ceil(.32*n),int(.8*n)+1):
            t=d0(n,k)
            for w in [t-1,t]:
                if w>=3:yield n,k,w
def run():
    lines=''.join(f"{n} {k} {w}\n"for n,k,w in grid())
    with open('tables/numgrid.csv','w')as f:subprocess.run(['build/numplan','7'],input=lines,text=True,stdout=f,check=True)
def read():
    out=[]
    for a in csv.DictReader(open('tables/numgrid.csv')):
        q={k:int(v)for k,v in a.items()if k!='plan'}
        q['plan']=a['plan']
        s=min(q[k]for k in ('full','b1','best'))
        q['joint']=s;q['classic']=min(q['disjoint'],q['uniform'])
        q['strengthened']=min(q['b1'],q['full'])
        q['gain']=q['classic']/max(1,s);q['gain2']=q['strengthened']/max(1,s)
        out.append(q)
    assert [(a['n'],a['k'],a['w'])for a in out]==list(grid())
    return out
def report():
    x=read()
    for w in [-1,0]:
        rows=[a for a in x if a['w']==d0(a['n'],a['k'])+w]
        print(w,len(rows),'saturations',sum(v['joint']>=4*10**18 for v in rows))
        for g in ['gain','gain2']:
            v=[u[g]for u in rows];y=max(rows,key=lambda a:a[g])
            print(g,sum(x>1.0000001 for x in v),sum(x>1.5 for x in v),median(v),geometric_mean(v),max(v),y['n'],y['k'],y['w'],y['plan'][:50])
if __name__=="__main__":
    if 'run'in sys.argv:run()
    report()
