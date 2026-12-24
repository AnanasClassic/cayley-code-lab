from collections import Counter,defaultdict
from statistics import mean
import csv,math,sys,itertools
import itemrun as i
from pathlib import Path
import flatdistance as f
def table(path=None):
    rows=list(csv.DictReader(open('tables/item-bound.csv')))
    times=list(csv.DictReader(open('tables/item-times.csv')))
    assert len(rows)==len(times)==1944
    try:
        g={(int(v['seed']),v['strategy'],v['join']):v for v in rows}
        assert len(g)==len(rows)
    except:raise
    stats=[];seeds=[];places=0;truth={};stage=Counter()
    for case in i.cases():
        seed,p,B,s,L=case
        n,H,blocks,T=i.c.make(*case)
        z=[]
        for a,b in itertools.product(('guided','random','reverse'),('ordered','half','auto')):
            v=g[(seed,a,b)];z.append(v)
            y={int(t)-1 for t in v['support'].split()}
            assert min(y)>=0 and max(y)<n and len(y)==int(v['weight'])
            assert all(len(set(e)&y)%2==0 for e in H)
            assert int(v['exact'])==int(v['weight']==v['lower']) and int(v['listed'])<=i.CAP
            if b=='auto'and a=='guided':
                for w in i.json.loads(v['stages']):stage[w[1]]+=1
        d=min(int(v['weight'])for v in z);q=max(int(v['lower'])for v in z)
        assert q<=d
        places+=int(q==d)
        if q==d:truth[seed]=d
        seeds.append(seed)
    print('H',len(seeds),'valid answers',len(rows),'exact union',places,'mixed stages',dict(stage))
    for b,a in itertools.product(('ordered','half','auto'),('guided','reverse','random')):
        vals=[g[seed,a,b]for seed in seeds]
        mean1=lambda c:round(mean(int(v[c])for v in vals),4)
        hit=sum(int(g[seed,a,b]['weight'])==d for seed,d in truth.items())
        print(b,a,sum(int(v['exact'])for v in vals),hit,mean1('lower'),mean1('weight'),mean1('listed'),max(int(v['stored'])for v in vals))
    pre=[(('guided',b),(a,b))for b in ('ordered','half','auto')for a in ('random','reverse')]
    pre+=[(('guided',b),('guided',a))for b,a in itertools.combinations(('ordered','half','auto'),2)]
    out=[]
    for u,v in pre:
        x=[int(g[(s,*u)]['exact'])-int(g[(s,*v)]['exact'])for s in seeds]
        a=x.count(1);b=x.count(-1);n=a+b
        p=min(1.,2.*(sum(math.comb(n,r)for r in range(min(a,b)+1))/(1<<n)))
        out.append(dict(first='-'.join(u),second='-'.join(v),wins=a,losses=b,ties=len(x)-n,p=p))
    last=0
    for j,d in enumerate(sorted(out,key=lambda v:v['p'])):
        last=max(last,min(1.,d['p']*(len(out)-j)));d['adjusted']=last
    for d in out:print(d['first'],d['second'],d['wins'],d['losses'],format(d['adjusted'],'.6g'))
    if path:i.c.write(out,path)
if __name__=='__main__':table(*sys.argv[1:])
