from compare import *
from collections import defaultdict
import itertools
S=statistics.mean
def read(p):
    with gzip.open(p,'rt') as f:return json.load(f)
def write(p,rows):
    with open(p,'w') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]))
        w.writeheader(); w.writerows(rows)
def at(e,t):
    return min((w for s,w,_ in e if s<=t),default=None)
def hit(e,target):
    return next((s for s,w,_ in e if w<=target),None)
def calc(rows):
    return dict(count=len(rows),wins=sum(d['diff']>0 for d in rows),ties=sum(d['diff']==0 for d in rows),losses=sum(d['diff']<0 for d in rows),mean_l=S(d['ours'] for d in rows),mean_s=S(d['sisyphus'] for d in rows),diff=S(d['diff'] for d in rows),delta_pp=S(d['delta_pp'] for d in rows),l_pct=S(d['ours']*100/d['n'] for d in rows),s_pct=S(d['sisyphus']*100/d['n'] for d in rows))
def bootstrap(rows,field):
    groups=defaultdict(lambda:defaultdict(list))
    for r in rows:groups[r['n'],r['k']][r['id']].append(r[field])
    assert all(len(g)==3 and all(len(s)==2 for s in g.values()) for g in groups.values())
    B=20000
    rng=random.Random(151216)
    out=[0.0]*B
    for key,g in sorted(groups.items()):
        ls=[S(v) for v in g.values()]
        opts=[sum(t)/(len(groups)*3) for t in itertools.product(ls,repeat=3)]
        out=[v+o for v,o in zip(out,rng.choices(opts,k=B))]
    out.sort()
    return out[499],out[-500]
def reach(rows):
    return dict(count=len(rows),l_hits=sum(r['l_hit'] for r in rows),s_hits=sum(r['s_hit'] for r in rows),l_sec=S(r['l_sec'] for r in rows),s_sec=S(r['s_sec'] for r in rows),both=sum(r['l_hit'] and r['s_hit'] for r in rows),l_first=sum(r['l_sec']<r['s_sec'] for r in rows),s_first=sum(r['l_sec']>r['s_sec'] for r in rows))
def collect(mode,full=True):
    hs=cases()
    plan=json.loads(Path('schedule.json').read_text())
    sched={(h['id'],s,m):(i,j,g) for i,w in enumerate(plan) for j,(h,s,m,g) in enumerate(w)}
    hist=mode=='historical'
    ours='SUM' if hist else 'Linear'
    secs=[1,2,5,10,20,30,60,100,120,180,300,450,600] if hist else [1,2,5]
    detail=[];reaches=[];trials=[]
    for h in hs:
        name=h['id']
        raw=None
        for s in SEEDS:
            rows=[]
            for m in [ours,'Sisyphus']:
                wave,lane,goal=sched[name,s,('Linear' if m=='SUM' else m)]
                folder='previous' if hist else ('warm/results' if mode=='warm' and wave==0 else 'results')
                f=Path(folder,f'{name}_{s}_{m}.json.gz')
                if not f.exists() and not full:break
                d=read(f)
                assert d['method']==m and d['seed']==s
                e=d['events']
                if full:
                    if raw is None:
                        path=Path('H',name)
                        raw=path.read_bytes() if path.exists() else matrix(h)
                    if hist:
                        assert d['id']==name and d['sha']==h['sha']
                    else:
                        assert (d['wave'],d['lane'],d['target'])==(wave,lane,goal) and d['h']==h
                    import compare
                    compare.SEC=secs[-1]
                    verify(h,raw,e)
                rows.append(e)
                trials.append(dict(series=mode,id=name,seed=s,method=m,wall=d['wall'],first=e[0][0],events=len(e),best=e[-1][1],started=d['started']))
            if len(rows)!=2:continue
            base=dict(series=mode,id=name,n=h['n'],k=h['k'],seed=s)
            a,b=rows
            for t in secs:
                x,y=at(a,t),at(b,t)
                if x is not None and y is not None:detail.append(dict(**base,t=t,ours=x,sisyphus=y,diff=y-x,delta_pp=(y-x)*100/h['n']))
            if not hist:
                x,y=hit(a,goal),hit(b,goal)
                reaches.append(dict(**base,target=goal,l_hit=x is not None,s_hit=y is not None,l_sec=x if x!=None else 5,s_sec=y if y!=None else 5,delta_time=(5 if y==None else y)-(5 if x==None else x),delta_hits=int(x!=None)-int(y!=None)))
    if full:assert len(trials)==240
    return detail,reaches,trials
def report(modes):
    detail=[];reaches=[];trials=[];summary=[];cells=[];times=[]
    for mode in modes:
        d,r,t=collect(mode)
        detail.extend(d);reaches.extend(r);trials.extend(t)
        for sec in sorted({v['t'] for v in d}):
            cut=[v for v in d if v['t']==sec]
            for n in [0,600,1200,2400,4080]:
                a=[v for v in cut if not n or v['n']==n]
                interval=bootstrap(a,'delta_pp') if (not n and len(a)==120) or (sec==5 and mode=='main') else ('','')
                result=dict(series=mode,n=n,t=sec,**calc(a),lo=interval[0],hi=interval[1])
                summary.append(result)
                if n==0 or (mode=='main' and sec==5):print(mode,sec,n,*[round(result[x],4) for x in ('wins','ties','losses','mean_l','mean_s','delta_pp')],interval)
            for n,k in sorted(set((v['n'],v['k']) for v in cut)):
                a=[v for v in cut if v['n']==n and v['k']==k]
                cells.append(dict(series=mode,t=sec,n=n,k=k,**calc(a)))
        if r:
            for n in [0,600,1200,2400,4080]:
                a=[v for v in r if not n or v['n']==n]
                val=dict(series=mode,n=n,**reach(a))
                val['time_lo'],val['time_hi']=bootstrap(a,'delta_time')
                val['hits_lo'],val['hits_hi']=bootstrap(a,'delta_hits')
                times.append(val);print(val)
    for path,rows in [('paired',detail),('targets',reaches),('trials',trials),('summary',summary),('cells',cells),('times',times)]:
        if rows:write(path+'.csv',rows)
if __name__=='__main__':report(['main','warm','historical'])
