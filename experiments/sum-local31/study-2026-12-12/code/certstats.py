"""Paired word quality and time-censored proofs are separate estimands."""
from compareresults import P,C,dump,digest,verify,metric
import math,collections,statistics,sys,json,gzip,itertools
from prepare import canonical
from qpanel import STIM
PAPERS=['cert48','modern48','pairlinux','macpair','gappair']
EXTRAS=['word','search','no_word']
NUMERIC={'BZ5','BZ-vector','Qubitserf-BZ','Qubitserf-CC','Qubitserf-MITM',*['Table1'+str(j) for j in range(1,6)]}
def avg(x):
    v=[s for s in x if s is not None]
    return statistics.fmean(v)if v else None
def checkrow(u,meta,A,T):
    name=meta['id'];m=u['method'];counts=u['counts'];events=u['events'];wall=u['wall']
    verify(meta,A,events,wall)
    vals=[r for r in events if r[0]<=T]
    w=vals[-1][1] if vals else None
    if 'weight'in u:assert w==u['weight']
    if m=='local':assert w is not None
    if m in NUMERIC:assert not events
    lo=u.get('lower');hi=u.get('upper')
    t=u.get('proof_time');status=u['term'];proof=False
    if t is not None:assert 0<t<=wall+.00002 and status=='proved'
    if m=='GUAVA':
        if t and t<=T:lo=hi=counts['final']
    if m=='Gurobi':
        b=counts.get('bound')
        if b and wall<=T and 0<b<=meta['n']:lo=math.ceil(b-1e-5)
        if t and t<=T:
            assert counts['status']==2 and w
            lo=hi=w
    if (t is not None and t>T) or status=='late':
        lo=hi=t=None;status='late'
    if lo is not None:
        if lo<=0:lo=None
        else:assert int(lo)==lo and lo<=meta['n'],(m,name,lo)
    if hi is not None:
        if hi<=0 or hi>meta['n']:hi=None
        else:assert int(hi)==hi
    if w:hi=min(hi or w,w)
    if t is not None:
        assert lo==hi and lo is not None and (not w or w==lo),(m,name,t,lo,hi,w)
        proof=True
    if m=='peel':
        k=counts
        assert k['n']==meta['n'] and k['k']==meta['k'] and k['weight']==events[-1][1] and k['exact']==(k['lower']==k['weight'])
        for q in k['stages']:
            if q['result']=='excluded':assert q['queries']==q['planned']
    if m=='m4riCC'and proof:assert counts['bounds'][:2]==[lo,hi]
    if m=='QEDist'and proof:assert counts['solver']['exact_distance']==lo and counts['solver']['witness_verified']
    if m=='TropiDist'and proof:assert counts['solver']['status']=='exact'
    if m.startswith('Qubitserf')and proof:assert counts['proven']and counts['distance']==hi
    if m=='MIP-SCIP'and proof:assert counts['status']==0
    return dict(method=m,term=status,kind='search' if m=='local'or m in STIM else 'proof',numeric=int(m in NUMERIC),
                budget=T,wall=wall,elapsed=t if proof else T,proof=int(proof),proof_time=t,
                lower=lo,upper=hi,weight=w,on_time=len(vals),improvements=len(events),late=len(events)-len(vals),
                first=vals[0][0]if vals else None,last=vals[-1][0]if vals else None,rc=counts.get('rc'),support=' '.join(map(str,vals[-1][2]))if vals else '')
def read(label,provisional=False):
    d=P('results',label);src=(d/'plan.json').read_bytes();v=json.loads(src)
    ismac=label in ('macpair','gappair')
    H={h['id']:h for h in json.load(open(v.get('source','common48')+'.json'))}
    it=v['groups'];M=list(v['methods']);T=v['sec']if ismac else v['seconds']
    assert len(set(q[0]for q in it))==len(it) and set(k[0] for k in it)<=set(H)
    if label in PAPERS:assert len(it)==len(H)==192 and T==120
    if ismac:assert digest(P('gapopen.py' if label=='gappair'else 'pairedmac.py').read_bytes())==v['code']
    seen={};slots={};hashes={};rows=[];completed=0
    for j,key in enumerate(it):
        i=key[0];order=key[-1];h=H[i]
        p=d/(i+'.json' if ismac else f'{j:05d}.json.gz')
        if provisional and not p.is_file():continue
        data=p.read_bytes()
        u=json.loads(data if ismac else gzip.decompress(data))
        repeat=0
        if ismac:
            from wakepair import replacement
            repeat,target,u=replacement(p,u)
            if u is None:
                if provisional:continue
                raise ValueError(('await complete uninterrupted block',target))
        completed+=1
        assert set(order)==set(M) and len(order)==len(M) and [r['method']for r in u['rows']]==order
        if ismac:
            s=v['seed'];host='Mac';alloc=label;cpu=None;job=None
            assert u['plan']==digest(src)and u['id']==i
        else:
            assert u['name']==i and u['seed']==key[1] and u['plan_sha']==digest(src)
            host=u['host'];job=u['slurm'];alloc=u['allocation'];s=u['seed'];cpu=u['cpu'][0]
            assert u['rank']==j%u['tasks'] and len(u['cpu'])==1
            assert seen.setdefault((alloc,host,cpu),u['rank'])==u['rank']
            assert slots.setdefault((alloc,u['rank']),(host,cpu))==(host,cpu)
            assert hashes.setdefault(alloc,u['binaries'])==u['binaries']
        raw=P(v.get('input','inputs'),i+'.txt').read_bytes()
        assert digest(raw)==h['sha256'] and canonical(raw)==(h['n'],h['n']-h['k'],h['rref_sha256'])
        A=[int(x,2)for x in raw.splitlines()]
        for l,r in enumerate(u['rows']):
            q=checkrow(r,h,A,T)
            rows.append(dict(panel=label,block=j,seed=s,name=i,n=h['n'],k=h['k'],family=h['family'],group=h.get('block',h['family']),
                  host=host,job=job,allocation=alloc,cpu=cpu,order=l,repeat=repeat,**q))
    print(label,completed,len(it),'groups',len(rows),'runs',sum(y['improvements']for y in rows),'verified words',len(slots),'slots',C(y['term']for y in rows))
    return rows
def upperwords(ids):
    # No timings or starts pooled with other series. A valid word gives an independent consistency check.
    matches=collections.defaultdict(list)
    for name in ('swift48','common48'):
        p=P('tables',name+'-runs.csv')
        if not p.exists():continue
        import csv
        for r in csv.DictReader(open(p)):
            if r['weight'] and r['name'] in ids:matches[r['name']].append((int(r['weight']),name+'.'+r['method']))
    return matches
def links(R,truth=None):
    seen=collections.defaultdict(list);claims=[];bad=[]
    for r in R:seen[r['name']].append(r)
    W=upperwords(seen)
    for i,rs in sorted(seen.items()):
        h=rs[0]
        if truth:W[i].append((truth[i],'enumeration'))
        caps=[(x['upper'],x['panel']+'.'+x['method'])for x in rs if x['upper']]
        words=W[i]+[(x['weight'],x['panel']+'.'+x['method'])for x in rs if x['weight']]
        floors=[(x['lower'],x['panel']+'.'+x['method'])for x in rs if x['lower']]
        if truth:floors.append((truth[i],'enumeration'))
        lo,src=max([(1,'trivial'),*floors])
        hi,top=min([(h['n'],'trivial'),*words,*caps])
        best=min(words)[0] if words else None
        solved=[x for x in rs if x['proof']]
        proofnames=sorted({x['method']for x in solved})
        vals=set(x['lower']for x in solved)
        active=set(x['panel']for x in rs)
        conflict=bool(lo>hi or len(vals)>1 or (truth and (truth[i]<lo or truth[i]>hi)))
        if conflict:bad.append([i,lo,src,hi,top,vals])
        assert best is None or best>=hi
        exact=lo if lo==hi and not conflict else None
        for r in rs:
            r.update(reference=exact,conflict=int(conflict),reached=int(r['weight']==exact)if exact and r['weight']else None,
                 excess=r['weight']-exact if exact and r['weight']else None,unique=int(r['proof']and len(proofnames)==1 and not conflict))
        claims.append(dict(name=i,family=h['family'],n=h['n'],k=h['k'],panels=len(active),lower=lo,upper=hi,best_word=best,
            exact=exact,one_solver=int(bool(solved)),has_witness=int(bool(exact and best==exact)),
            conflict=int(conflict),confirming_methods=len(proofnames),methods='+'.join(proofnames),
            lower_from=src,upper_from=top,verified_reference=truth[i] if truth else None))
    if bad:print('CONFLICT',len(bad),bad[:8])
    return claims,bad
def summary(R,scope='all'):
    A={};by=collections.defaultdict(list);out=[]
    for r in R:
        if scope!='all'and scope!=r['group']:continue
        if r['method']=='local':A[r['name']]=r['weight']
        by[r['method']].append(r)
    for m,rs in by.items():
        if m=='local':continue
        n=len(rs);attempts=[r for r in rs if r['term']!='size_limit']
        ok=[r for r in attempts if r['proof']and not r['conflict']]
        times=[r['proof_time']for r in ok];T=rs[0]['budget']
        B={r['name']:r['weight'] for r in rs if r['weight']}
        ids=sorted(A.keys()&B.keys());z=metric(ids,A,B)
        gaps=[r['upper']-r['lower'] for r in rs if r['upper'] and r['lower']]
        out.append(dict(panel=rs[0]['panel'],group=scope,method=m,kind=rs[0]['kind'],numeric=int(m in NUMERIC),budget=T,
            H=n,attempted=len(attempts),size_limit=n-len(attempts),words=len(B),misses=n-len(B),
            **dict(zip(('paired','our_mean','other_mean','delta','wins','losses','ties'),z)),
            proofs=len(ok),witnessed_proofs=sum(bool(r['weight'])for r in ok),unique=sum(r['unique']for r in ok),
            rmst=avg(r['elapsed']if not r['conflict'] else T for r in attempts)if rs[0]['kind']=='proof'else None,
            mean_solved=avg(times),lower_count=sum(bool(r['lower'])for r in rs),upper_count=sum(bool(r['upper'])for r in rs),
            mean_lower=avg(r['lower']for r in attempts),mean_upper=avg(r['upper']for r in attempts),mean_gap=avg(gaps),pairs_gap=len(gaps),
            hits=sum(A.get(r['name'])==r['lower'] for r in ok),excess=avg(A[r['name']]-r['lower']for r in ok if r['name']in A),
            conflicts=sum(x['conflict']for x in rs),limited=sum(r['term']=='limit'for r in rs),errors=sum(r['term']=='solver_exit'for r in rs),
            memory=sum(r['term']=='memory'for r in rs),invalid=sum(r['term'] in ('late','unresolved')for r in rs),
            late=sum(r['late']for r in rs),**{'proof'+str(t):sum(v<=t for v in times) for t in (1,5,15,30,60,90,120,300,600) if t<=T}))
    return out
def report(labels=PAPERS,stem='proof',provisional=False,truth=None):
    rows=[r for label in labels for r in read(label,provisional)]
    assert rows
    C0,bad=links(rows,truth)
    tag=stem+('-partial'if provisional else '')
    out=[]
    for label in labels:
        R=[r for r in rows if r['panel']==label]
        if not R:continue
        for scope in ['all',*sorted(set(r['group']for r in R))]:out.extend(summary(R,scope))
    for title,t in [('runs',rows),('bounds',C0),('main',out)]:dump('tables/'+tag+'-'+title+'.csv',t)
    print(tag,'unique H',len(C0),'exact',sum(bool(x['exact'])for x in C0),'by one solver',sum(x['one_solver']for x in C0),'witnessed',sum(x['has_witness']for x in C0))
    for r in out:
        if r['group']=='all':print(*[str(round(r[k],4))if isinstance(r[k],float)else str(r[k])for k in 'panel method H attempted proofs rmst paired our_mean other_mean delta wins losses ties hits errors memory'.split()])
    assert not bad,'check discrepancies before issuing'
    return rows,C0,out
if __name__=="__main__":
    report([q for q in PAPERS if P('results',q,'plan.json').exists()],provisional='--partial'in sys.argv)
