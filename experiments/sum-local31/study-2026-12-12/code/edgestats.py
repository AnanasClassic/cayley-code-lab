"""Audit and timing of the boundary certificate. Use matrix-level inference."""
from pathlib import Path
import json,gzip,statistics as st,collections,sys
import edgeaudit,coverstats
from panostats import write
def get(label='edgedev',primary='eqblend'):
    import exaudit
    past=exaudit.validate_case
    try:
        exaudit.validate_case=edgeaudit.validate_case
        rows=coverstats.trial_data(label)
    finally:
        exaudit.validate_case=past
    coverstats.paired_summary(label,rows,primary)
    by={(r['name'],r['seed'],r['method']):r for r in rows}
    detail=[]
    for f in sorted(Path('results',label).glob('*.json.gz')):
        u=json.load(gzip.open(f));name,seed,_=u['group']
        for m,v in u['records'].items():
            r=by[name,seed,m]
            for w in v.get('windows',[]):
                if 'contract' not in w:continue
                W,k2,num,extra,empty,L,*T=w['contract']
                detail.append(dict(name=name,seed=seed,family=r['family'],method=m,n=r['n'],k=r['k'],W=W,b=w['b'],a=len(w['sets']),dual=w['e'],
                    cost=w['ns'],k2=k2,rank=num,extra=extra,col=L,empty=empty,completed='close'in w or r['lower']>W,
                    seconds=r['time'],before=by[name,seed,'steady']['time']))
    if detail:write(label+'-contract',detail)
    for m in sorted(set(r['method']for r in rows)):
        x=[r for r in detail if r['method']==m]
        a=[r for r in rows if r['method']==m]
        if x:
            print(m,'n',len(x),'on',len(set(t['name']for t in x)),'empty',sum(t['empty']for t in x),'drop',round(st.mean(t['rank']for t in x),2),'extra',round(st.mean(t['extra']for t in x),2),'prep s',round(st.mean(t['prep']for t in a),5),'kernel',round(st.mean(t['time']-t['prep']for t in a),5),'touched',dict(collections.Counter(t['W']%3 for t in x)))
if __name__=='__main__':get(*sys.argv[1:])
