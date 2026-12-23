"""Descriptive splits fixed from preemption boundaries. No new tests."""
import csv,statistics,collections,json,sys
from pathlib import Path
from divstats import write
from horizonstats import plan
def analyze(label):
    src=Path('tables',label+'-runs.csv')
    data=list(csv.DictReader(src.open()))
    p=json.load(open('results/'+label+'/plan.json'))
    rows=collections.defaultdict(dict)
    for x in data:
        key=x['name'],int(x['seed'])
        assert x['tag']not in rows[key]
        rows[key][x['tag']]=x
    M,pairs,anchor=plan(label)
    bounds={'tablelong':(110,120),'divlong':(160,192)}
    n1,n2=bounds[label]
    cuts=[(0,n1*3,'first'),(n1*3,n2*3,'boundary'),(n2*3,len(rows),'last')]
    if label=="tablelong":
        cuts+=[(360,720,"middle-clean"),(720,750,"second-boundary"),(750,900,"last-clean")]
    keys=[(h,i)for h,i,_ in p['groups']]
    assert set(keys)==set(rows)and len(keys)==len(rows)
    def wave(k):
        x={v['job']for v in rows[k].values()};assert len(x)==1
        return next(iter(x))
    strata={s:keys[l:r]for l,r,s in cuts if l<r}
    for t in sorted(set(map(wave,rows))):
        strata['allocation-'+t]=[k for k in keys if wave(k)==t]
    assert [len(sub)for s,sub in strata.items()if s.startswith('allocation-')]==([336,396,168]if label=='tablelong'else[513,63])
    out=[]
    for s,K in strata.items():
        cnt=collections.Counter(k[0]for k in K)
        if not s.startswith('allocation-'):assert set(cnt.values())=={3}
        for m,b in pairs:
            P=[]
            for k in K:
                x,y=rows[k][m],rows[k][b]
                assert x['job']==y['job']and x['cpu']==y['cpu']and x['n']==y['n']
                P.append((int(x['t120']),int(y['t120']),int(x['n'])))
            D=[100*(a-b0)/n for a,b0,n in P]
            avg=statistics.mean
            r=dict(subset=s,first=m,other=b,H=len(cnt),groups=len(P),complete=sum(i==3 for i in cnt.values()),
                    first_mean=avg(a for a,_,_ in P),second_mean=avg(a for _,a,_ in P),delta_pp=avg(D))
            out.append(r)
            if b in ('prior','regular','native','direct'):print(s,m,b,len(P),round(avg(D),5))
    write(label+'-split',out)
if __name__=='__main__':analyze(sys.argv[1])
