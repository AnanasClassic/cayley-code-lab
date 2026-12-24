"""Audit fixed projection experiments and compare within identical inputs."""
from mergetest import *
from maccheck import enumerator
from panostats import ci
from analysis import write
from cutlib import exact
import numpy as np
import statistics as st
def audit(label):
    base=Path('results',label);p=json.load(open(base/'plan.json'))
    H={v['id']:v for v in p['cases']};cs=collections.Counter();seen={};progs={};rows=[]
    files=list(base.glob('*.json.gz'));assert len(files)==len(p['groups'])
    assert len({(v['name'],v['seed'])for v in p['groups']})==len(H)*2
    oracle_records=[]
    with subprocess.Popen(['build/dual_hist'],stdin=subprocess.PIPE,stdout=subprocess.PIPE,text=True,bufsize=1)as app:
        for j,a in enumerate(p['groups']):
            f=base/f'{j:05d}.json.gz';obj=json.loads(gzip.decompress(f.read_bytes()))
            name=a['name'];raw=Path('inputs',name+'.txt').read_bytes()
            assert digest(raw)==H[name]['sha']
            n,h,g,v=gen(raw);k=len(g);seed=a['seed']
            assert (name,seed)==(obj['name'],obj['seed'])
            assert len(obj['cpu'])==1;key=(obj['slurm'],obj['rank']);unit=(obj['host'],obj['cpu'][0])
            assert seen.setdefault(key,unit)==unit
            for build,b in obj['programs'].items():assert progs.setdefault(build,b)==b
            assert len(obj['rows'])==len(a['schedule'])==3*len(p['builds'])
            cards=[];bounds={};sig={};book=collections.defaultdict(list)
            for win in a['views']:
                U=win['U'];t=win['t'];m=len(U)
                c,ans=enumerator(app,[v[x]for x in U],t)
                assert c==win['c']==m-k and len(set(U))==m and 0<=min(U)<=max(U)<n
                assert {q:list(z)for q,z in rules(m,t).items()}==win['rules']
                cards.append(ans[t]);cs['views']+=1;cs['dual']+=1<<c;cs['matches']+=ans[t]
                oracle_records.append(dict(name=name,seed=seed,t=t,m=m,c=c,count=ans[t],dual=1<<c,spectrum=' '.join(map(str,ans))))
            for (i,build,order),trials in zip(a['schedule'],obj['rows']):
                assert len(order)==len(trials)==sum(len(v['rules'])for v in a['views'])
                for (idx,method),r in zip(order,trials):
                    w=a['views'][idx];z=w['rules'][method]
                    safety(r,n,h,k,v,w['U'],w['t'],z,cards[idx])
                    assert r['reps']==p['maxrep'] or r['wall']>=p['min_ms']*.001-1.e-9
                    assert bounds.setdefault(idx,r['d'])==r['d']
                    desc=tuple(r[q]for q in KEYS if q not in ['reps','cpu','wall','updates'])+(tuple(r['word']),tuple(r.get('plan',[])))
                    assert sig.setdefault((idx,method),desc)==desc
                    book[idx,method,build].append(r)
                    cs['experiments']+=1;cs['reps']+=r['reps'];cs['checks']+=int(bool(r['word']))
            for (idx,method,build),data in book.items():
                assert len(data)==3
                w=a['views'][idx];r=data[0];t=w['t'];m=r['m'];c=r['c']
                b,ref=exact(m,t);v0=r['builds']+r['probes']
                row=dict(name=name,family=H[name]['family'],seed=seed,n=n,k=k,t=t,m=m,c=c,method=method,build=build,
                      minimal=ref,records=v0,logical=(2 if r["mode"] <10 else 1)*r["builds"]+r["probes"],optimum=int(v0==ref),card=cards[idx],
                      **{q:r[q] for q in ['builds','probes','peak','matches','d','tests','encounters']})
                ns=pred=hist=joins=manual=residual=None
                cuts=acts=''
                if 'plan'in r:
                    manual,atoms,residual,pred,ns,*parts=r['plan']
                    if not manual:
                        B,Q,P,hist,joins=trace(m,t,parts[:t],parts[t:])
                        cuts=' '.join(map(str,parts[:t]));acts=' '.join(map(str,parts[t:]))
                    else:ns=None
                row.update(estimated=pred,expected=comb(m,t)/2**(c-r['even']),ns=ns,hist=hist,joins=joins,cuts=cuts,acts=acts,manual=manual,residual=residual)
                for q in ('wall','cpu'):
                    row[q]=st.median(x[q]/x['reps'] for x in data)
                rows.append(row)
        app.stdin.close();assert app.wait()==0
    assert len(seen)==len(set(seen.values()))
    write(label+'-mac',oracle_records);write(label+'-layers',rows)
    print('verified',cs,'workers',len(seen),'native and scalar binaries',progs,flush=True)
    return rows
