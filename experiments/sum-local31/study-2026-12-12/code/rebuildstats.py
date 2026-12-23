from rebuilddevplan import *
from veilstats import load,write,unpack,mean,Counter
def extra(p,H,r):
    z=unpack(p,H,r);args=r['method'].split('/')
    logs=[s[2:]for s in r["counts"]["record"]if s[:2]==['F','extra']]
    if logs:
        assert len(logs)==1
        high,b,asked,seen,miss,found=map(int,logs[0])
        assert high==int(args[1])>>8
        m=z['r']
        assert 0<=b<=z['passes']<=int(args[2]) and asked==b*(m-1)*(m-2)//2
        assert miss<=asked and 0<=found<=seen<=8*asked
        z.update(high=high,extra_pass=b,extra_probes=asked,extra_visits=seen,extra_truncated=miss,extra_hits=found)
        rec=[t[2:]for t in r['counts']['record']if t[:2]==['F','recover']]
        assert len(rec)==1
        pr,pn,fr,total,good,joined,exam,hits=map(int,rec[0])
        assert 0<=hits<=exam<=250000*total and 0<=good<=total<=z['passes']-b
        if high>=32:assert pr<=fr==z['lr'] and pr<=m and (not total or fr==z['found'])
        else:assert pr==pn==fr==total==good==0
        z.update(pre_rank=pr,pre_all=pn,unif=total,done=good,joined=joined,visits=exam,hits=hits)
    return z
def dev():
    l='rebuilddev';p,H,M,S,rows=load(l);A=design()
    assert len(A)==len(M)==42 and len(rows)==8400 and len(H)==100 and set(A.values())==set(M)
    rec=[extra(p,H,r)for r in rows]
    write(l+'-runs',rec)
    totals=[];winners={}
    for g,test in [('all',lambda z:True),('extra',lambda z:z['extra']>0),('bare',lambda z:not z['extra']),('J3',lambda z:z['J']==3),('J45',lambda z:z['J']in(4,5)),('J67',lambda z:z['J']>=6)]:
        out=[]
        for tag,m in A.items():
            R=[v for v in rec if v['method']==m and test(v)]
            x=dict(group=g,tag=tag,N=len(R),method=m,primary=mean(100*z['wall']/z['n']for z in R),
                  early=mean(100*z['early']/z['n']for z in R),weight=mean(z['wall']for z in R),
                  active=sum(v['via']in(3,4)for v in R),partial=sum(v['via']==4 for v in R),complete=sum(v['via']==3 for v in R),
                  rank=mean(z.get('lr',0)/z['r']for z in R),setup=mean(v.get('setup',0)for v in R),maxsetup=max(v.get('setup',0)for v in R),
                  extra_pass=mean(v.get('extra_pass',0)for v in R),pre_rank=mean(v.get('pre_rank',0)/v['r']for v in R),unif=mean(v.get('unif',0)for v in R),done=mean(v.get('done',0)for v in R))
            out.append(x)
        out.sort(key=lambda t:(t['primary'],t['early'],t['tag']))
        W={key:next(y['tag']for y in out if y['tag'].startswith(pre))for key,pre in [('all',''),('g0','g0-'),('g1','g1-'),('g3','g3-'),('u0','u0-'),('u1','u1-'),('u2','u2-'),('uniform','u'),('q','q')]}
        winners[g]=W;totals.extend(out)
        print(g,W)
        for tag in dict.fromkeys([*W.values(),'g0-40','g3-40']):
            x=next(v for v in out if v['tag']==tag)
            print(tag,*(round(x[y],5)for y in ('primary','weight','active','partial','rank','setup','maxsetup')))
    write(l+'-totals',totals);Path('tables/rebuilddev-winners.json').write_text(json.dumps(winners,indent=2)+'\n')
if __name__=="__main__":dev()
