"""Audit fixed projection experiments and compare within identical inputs."""
from joinfair import *
from maccheck import enumerator
from panostats import ci
from analysis import write
from cutlib import exact
import numpy as np
import statistics as st
def audit():
    base=Path('results/joinfair');p=json.load(open(base/'plan.json'))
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
            assert len(obj['rows'])==len(a['schedule'])==6
            cards=[];bounds={};sig={};book=collections.defaultdict(list)
            for win in a['views']:
                U=win['U'];t=win['t'];m=len(U)
                c,ans=enumerator(app,[v[x]for x in U],t)
                assert c==win['c']==m-k and len(set(U))==m and 0<=min(U)<=max(U)<n
                assert {q:list(z)for q,z in plans(m,t).items()}==win['rules']
                cards.append(ans[t]);cs['views']+=1;cs['dual']+=1<<c;cs['matches']+=ans[t]
                oracle_records.append(dict(name=name,seed=seed,t=t,m=m,c=c,count=ans[t],dual=1<<c,spectrum=' '.join(map(str,ans))))
            for (i,build,order),trials in zip(a['schedule'],obj['rows']):
                assert len(order)==len(trials)==28
                for (idx,method),r in zip(order,trials):
                    w=a['views'][idx];z=w['rules'][method]
                    safety(r,n,h,k,v,w['U'],w['t'],z,cards[idx])
                    assert r['reps']==p['maxrep'] or r['wall']>=p['min_ms']*.001-1.e-9
                    assert bounds.setdefault(idx,r['d'])==r['d']
                    desc=tuple(r[q]for q in KEYS if q not in ['reps','cpu','wall','updates'])+(tuple(r['word']),)
                    assert sig.setdefault((idx,method),desc)==desc
                    book[idx,method,build].append(r)
                    cs['experiments']+=1;cs['reps']+=r['reps'];cs['checks']+=int(bool(r['word']))
            for (idx,method,build),data in book.items():
                assert len(data)==3
                w=a['views'][idx];r=data[0];t=w['t'];m=r['m'];c=r['c']
                b,ref=exact(m,t);v0=r['builds']+r['probes']
                row=dict(name=name,family=H[name]['family'],seed=seed,n=n,k=k,t=t,m=m,c=c,method=method,build=build,
                      minimal=ref,records=v0,logical=2*r['builds']+r['probes'],optimum=int(v0==ref),card=cards[idx],
                      **{q:r[q] for q in ['builds','probes','peak','matches','d','tests','encounters']})
                for q in ('wall','cpu'):
                    row[q]=st.median(x[q]/x['reps'] for x in data)
                rows.append(row)
        app.stdin.close();assert app.wait()==0
    assert len(seen)==len(set(seen.values()))
    write('joinfair-mac',oracle_records);write('joinfair-layers',rows)
    print('verified',cs,'workers',len(seen),'native and scalar binaries',progs,flush=True)
    return rows
def summarize(rows):
    from collections import defaultdict
    groups=['all','odd','even','low-c','high-c','5','6','7','8']
    idx={(r['name'],r['seed'],r['t'],r['method'],r['build']):r for r in rows}
    assert len(idx)==len(rows)
    out=[]
    for build in ['native','scalar']:
        for primary in ['path','dp']:
            for group in groups:
                left=[r for r in rows if r['build']==build and r['method']==primary and (group=='all' or group==str(r['t'])or group==('odd'if r['t']%2 else'even')or group==('low-c'if r['c']%2==0 else 'high-c'))]
                valid=[r for r in left if r['optimum']]
                by=defaultdict(list);methods=['fixed','faces','rotHalf','rotAny','anchor','path','dp']
                fields=['wall','cpu','records','logical','peak','encounters','tests']
                for r in left:
                    line=[]
                    for m in methods:
                        q=idx[r['name'],r['seed'],r['t'],m,r['build']]
                        for z in fields:line.append(math.log(max(1e-12,q[z])/max(1e-12,r[z])))
                    by[r['name'],r['family']].append(line)
                X=np.array([np.mean(vals,axis=0) for vals in by.values()])
                lo,hi=np.exp(ci(X,[key[1]for key in by],20000 if group=='all' else 5000))
                ratio=np.exp(X.mean(axis=0))
                for j,m in enumerate(methods):
                    w=j*len(fields)
                    row=dict(group=group,primary=primary,compared=m,build=build,H=len(by),views=len(left),
                             unconstrained=len(valid),wins=sum(X[:,w]>0),ties=sum(X[:,w]==0),losses=sum(X[:,w]<0))
                    for i,q in enumerate(fields):row.update({q:ratio[w+i],q+'_lo':lo[w+i],q+'_hi':hi[w+i]})
                    out.append(row)
                    if group=='all' and primary=='path':
                        print(build,m,'ratio',*(round(row[q],5)for q in ['wall','wall_lo','wall_hi','cpu','records','logical','peak']),row['wins'],row['losses'],'equal V',len(valid),flush=True)
    write('joinfair-contrasts',out)
if __name__=='__main__':summarize(audit())
