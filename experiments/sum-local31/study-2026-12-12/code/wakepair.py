"""Retain both original and replacement records across machine sleep on Darwin."""
from pathlib import Path
import json,time,hashlib,sys
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def bad(x):return any(v['wall']>123. for v in x['rows'])
def replacement(p,v,verbose=False):
    folder=p.parent/'wakeup'
    k=0
    while bad(v):
        k+=1
        q=folder/f'{p.stem}-{k:02d}.json'
        if verbose:print('interrupted',p,k-1,[round(a['wall'],2)for a in v['rows']],flush=True)
        if not q.is_file():return k,q,None
        w=json.loads(q.read_bytes())
        assert w['original']==sha(p) and w['id']==v['id'] and w['plan']==v['plan']
        assert w['attempt']==k and [a['method']for a in w['rows']]==[a['method']for a in v['rows']]
        v=w
    return k,None,v
def run():
    from web171plan import freeze
    from commonspec import inputs
    import pairedmac as a,gapopen as b
    h={x['id']:x for x in inputs('common48')}
    for panel,module in [('gappair',b),('macpair',a)]:
        env=None
        root=Path('results',panel)
        pl=json.loads((root/'plan.json').read_bytes())
        assert pl['sec']==120 and pl['seed']==module.SEED and pl['binary']==sha(Path('build/geosearch'))
        assert pl['code']==sha(Path(module.__file__))
        if module==b:assert pl['gap']==sha(module.GAP)and pl['src']==sha(module.SRC)
        for i,order in pl['groups']:
            path=root/f'{i}.json'
            if not path.is_file():continue
            u=json.load(path.open())
            assert u['plan']==sha(root/'plan.json')and u['id']==i
            assert order==[z['method']for z in u['rows']]
            k,q,v=replacement(path,u,True)
            if v:continue
            if module==a and env is None:gp,env=a.getg();a.warm(gp,env)
            p=Path('inputs',i+'.txt')
            assert sha(p)==h[i]['sha256']
            rows=[]
            for m in order:
                p.read_bytes()
                t0,t1=time.time(),time.monotonic()
                r=module.pair(h[i],m,120.,*([gp,env]if module==a else []))
                dt=time.time()-t0
                r['uptime']=time.monotonic()-t1;r['interval']=[t0,t0+dt]
                rows.append(r);print(i,m,k,r['wall'],r['uptime'],flush=True)
            out=dict(id=i,plan=u['plan'],rows=rows,original=sha(path),attempt=k)
            freeze(q,out)
            assert not bad(out),q
        if env:env.dispose()
if __name__=='__main__':run()
