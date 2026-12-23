from bandstats import verify,contrast
import cycleaudit as app
from panostats import write
from twinstats import holm
from pathlib import Path
import collections,math,json,gzip,statistics as st,csv,sys
ALT=[('sysStair','sysPlain'),('cycHist','cycRawHist'),('cycleonly','cycleplain'),('cycHist','cycleonly'),('cycHybrid','cycleonly'),
     ('cycHybrid','cycHist'),('cycHist','sysStair'),('cycHybrid','sysStair'),('prefixFree','sysStair'),('prefixMix','sysStair'),('cyclepair','sysStair'),
     ('prefixMix','prefixStrict'),('prefixFree','prefixStrict'),('prefixMix','cyclepair'),('prefixFree','cyclepair'),('prefixMix','prefixFree'),
     ('cyclepair','pair'),('prefixMix','pair'),('prefixFree','pair'),('prefixMix','orbdual'),('pair','sysStair'),('pair','orbdual'),('cyclestrict','orbdual')]
def extra(label,rows):
    root=Path('results',label);plan=json.load(open(root/'plan.json'))
    by={(r['name'],r['seed'],r['method']):r for r in rows}
    grid=collections.defaultdict(list);cases=[]
    for f in sorted(root.glob('*.json.gz')):
        u=json.load(gzip.open(f));name,seed,_=u['group'];rr=u['records']
        for m,v in rr.items():
            r=by[name,seed,m];wins=v.get('windows',[])
            x=dict(name=name,seed=seed,method=m,family=r['family'],n=r['n'],k=r['k'],seconds=r['time'],solved=r['solved'],warm=r['probe_d'],d=r['d'],
              direct=len(v.get('plans',[])),potential=len(v.get('extra_paths',[])),plain=sum(1 for w in wins if w['special']<4),
              shifts=sum(w['special']==4 for w in wins),active=sum('image'in w for w in wins),stairs=sum(w['special']==5 for w in wins),
              firstlen=0,period=0,firsts=0,target=0,cost=0)
            for w in wins:
                if w['special']==5:
                    z,d=w['ballot'];m0=len(w['sets'][0][-1])
                    if not x['period']:x.update(firstlen=m0,period=z,firsts=w['sets'][0][1],target=w['w'],cost=w['ns'])
                    if m in ('sysStair','sysPlain'):assert m0==r['k']==w['sets'][0][1]
            for field in ('builds','queries','projected_words','kernel','warm','prep'):
                x['t_'+field if field=='warm' else field]=r[field]
            cases.append(x);grid[m].append(x)
    for m,v in sorted(grid.items(),key=lambda g:sum(q['seconds']for q in g[1])):
        print(m,len(v),'sec',round(st.mean(x['seconds']for x in v),5),'done',sum(x['solved']for x in v),
              'routes',*[sum(x[k]>0 for x in v)for k in ('direct','plain','shifts','active','stairs','potential')])
    write(label+'-profile',cases)
    return cases
def run(label,P=None,A=None):
    rows=verify(label,app);extra(label,rows)
    contrast(label,rows,list(dict.fromkeys((P or [])+(A or [])+ALT)))
    if P:
        res=list(csv.DictReader(open('tables/'+label+'-comparisons.csv')))
        v=[r for r in res if r['group']=='all'and (r['method'],r['control'])in P]
        assert len(v)==len(P)
        write(label+'-primary',holm(v))
        for r in v:print('primary',r['method'],r['control'],r['delta'],r['lo'],r['hi'],r['holm'])
if __name__=='__main__':run('cycledev')
