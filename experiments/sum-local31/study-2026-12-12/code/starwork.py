"""Diagnostic only. Job 189704 is never used for wall-time inference.
Compare full best-improvement transcripts at the same work in two runs.
"""
from pathlib import Path
import itertools,collections,statistics,sys,json,gzip
from divstats import META,canonical,digest,verify,write
from starlongplan import arms

def read(path,name,key,order):
    v=json.loads(gzip.decompress(path.read_bytes()))
    assert v['name']==name and v['seed']==key and [q['method']for q in v['rows']]==order
    tracks={}
    for q in v['rows']:
        ev=q['events'];verify(name,ev)
        r=q['counts'];T=[x for x in r['record']if x[0]=='U']
        assert len(T)==len(ev)>0
        events=[]
        for x,(t,w,S) in zip(T,ev):
            l,u,m,b,c=(int(x[2]),int(x[3]),x[6],int(x[4]),int(x[5]))
            assert l==w and 0<=b<=r['bases']and 1<=c<=r['checks']
            events.append((b,c,w,u,m,tuple(S)))
        assert all(b<=d and c<=e and w>v0 for (b,c,w,*_),(d,e,v0,*_)in zip(events,events[1:]))
        tracks[q['method']]=(r['bases'],r['checks'],events)
    return v,tracks
def run(partial=False):
    for f in ('{}.json','results/{}/plan.json'):
        assert Path(f.format('starlong')).read_bytes()==Path(f.format('starclean')).read_bytes()
    meta=json.load(open('starlong.json'));META.update({h['id']:h for h in meta})
    for h in meta:
        x=Path('inputs',h['id']+'.txt').read_bytes()
        assert digest(x)==h['sha256']and canonical(x)==(h['n'],h['r'],h['rref_sha256'])
    plan=json.load(open('results/starlong/plan.json'))
    assert len(plan['groups'])==900 and len(meta)==300
    methods=arms();slots=collections.defaultdict(dict)
    out=[];allcounts=[];N=0;words=0;signatures=set()
    for i,(name,key,order) in enumerate(plan['groups']):
        paths=[Path('results',z,f'{i:05d}.json.gz')for z in ('starlong','starclean')]
        if partial and any(not p.exists()for p in paths):continue
        X=[]
        for p in paths:
            v,t=read(p,name,key,order)
            signatures.add(v['binaries']['harris'])
            coord=(v['host'],*v['cpu'])
            assert len(coord)==2 and slots[v['slurm']].setdefault(v['rank'],coord)==coord
            X.append(t);words+=sum(len(z[2])for z in t.values())
        for j,metric in enumerate(('bases','checks')):
            G=min(t[m][j]for t in X for m in order)-1
            assert G>0
            for tag,m in methods.items():
                lim=min(t[m][j]for t in X)-1
                A,B=([q for q in t[m][2]if q[j]<=lim]for t in X)
                assert A==B and A,(i,j,m)
                N+=len(A)
                view=[q for q in A if q[j]<=G]
                assert view
                out.append(dict(name=name,key=key,tag=tag,metric=metric,common=G,paired=lim,
                           improvements=len(A),weight=view[-1][2],n=META[name]['n'],family=META[name]['family']))
    assert len(signatures)==1
    print(len(out)//8,'matched groups',words,'verified words',N,'matched improvements across two work metrics')
    for job,C in slots.items():print(job,len(C),'workers on',len(set(C.values())),'distinct slots')
    if partial:return
    assert len(out)==7200 and len(set(slots['189735'].values()))==18 and len(set(slots['189704'].values()))==12
    summary=[]
    W={(v['name'],v['key'],v['tag'],v['metric']):v for v in out};assert len(W)==len(out)
    for metric in ('bases','checks'):
        for tag in methods:
            if tag=='star':continue
            R=collections.defaultdict(list);caps=[]
            for h,k,_ in plan['groups']:
                x=W[h,k,'star',metric];y=W[h,k,tag,metric];caps.append(x['common'])
                R[h].append(100*(x['weight']-y['weight'])/x['n'])
            assert len(R)==300 and all(len(a)==3 for a in R.values())
            D=[statistics.mean(z)for z in R.values()]
            row=dict(metric=metric,first='star',other=tag,H=len(D),min_cap=min(caps),median_cap=statistics.median(caps),
                       max_cap=max(caps),delta_pp=statistics.mean(D),wins=sum(x<0 for x in D),ties=sum(x==0 for x in D),losses=sum(x>0 for x in D))
            print(row);summary.append(row)
    write('starwork-validation',out);write('starwork-summary',summary)
if __name__=='__main__':run('--partial'in sys.argv)
