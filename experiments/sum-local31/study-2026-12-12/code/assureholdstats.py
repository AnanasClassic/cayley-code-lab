from assurecases import digest,raw,canonical,make,FAMILIES
from assureholdplan import arms
from certcheck import test_log
from panostats import ci,sign,write
from collections import Counter,defaultdict
from pathlib import Path
from statistics import mean,median
from functools import lru_cache
import gzip,json,numpy as np,sys,multiprocessing as mp

L='assurehold';root=Path('results',L)
def readcase(item):
    path=Path('inputs',item['id']+'.txt')
    n,d,D=item['n'],item['dim'],item['D'];f=item['family']
    H,Z,m,space=make(n,d,D,f,item['seed'])
    assert raw(n,H)==path.read_bytes() and digest(raw(n,H))==item['sha256']
    assert digest(raw(n,canonical(Z,n)))==item['truth']and len(Z)==item['rank_short']
    assert item['minimum']==m and item['space']==space
    return item['id']
def one(tup):
    j,item,seed,order,p=tup;h=item['id']
    g=json.loads(gzip.decompress((root/f'{j:05d}.json.gz').read_bytes()))
    assert g['name']==h and g['seed']==seed and len(g['cpu'])==1 and [r['tag']for r in g['rows']]==order
    assert set(order)=={tag for tag,z in p['arms'].items()if item['space']=='kernel' or z['goal']!='minimum'}and len(order)==len(set(order))
    out=[];traces={}
    for q in g.pop('rows'):
        tag=q['tag'];m=p['arms'][tag];goal=m['goal']
        assert all(q[k]==v for k,v in m.items()) and q['space']==item['space'] and q['D']==item['D']
        assert all(q[k]==p[k]for k in('limit','seconds','stake','alpha'))and q['seed']==str(seed)
        assert q['n']==item['n']and q['r']==item['dim']
        b=q['breadth'];observed=q['final'][0]
        if q['labels']:
            assert len(q['labels'])==q['projections']
            for row,info in zip(q['log'],q['labels']):
                ix,enabled,chains,skip,over,big=info
                assert ix==row[0] and 0<=chains<=row[10] and 0<=skip and 0<=over and big==int(row[5]>63)
                assert not enabled or q['skip'] and not (chains and q['skip']==1)
                if not enabled:assert not chains and not skip
        else:assert not q['projections']
        ground=item['rank_short']
        first,fixed,truth,premature=test_log(q,Path('inputs',h+'.txt'),known=ground if goal=='span' else None)
        target=fixed if q['fixed']else first
        complete=target is not None
        if complete:assert b*target==q['projections']
        if q['space']=='kernel':
            if q['best']is not None:assert q['best']==item['minimum']
        if goal=='minimum':
            # Ground truth equal to D or known to exceed D.
            cutoff=item['minimum']or q['D']+1
            right=q['lower']==cutoff and q['best']==item['minimum']
            assert q['lower']<=cutoff and q['exact_lower']<=cutoff
            assert not complete or right
        else:
            right=observed==ground
            assert observed<=ground and not premature
        witness=len(q['changes']);traces[tag]=q
        success=complete and right and q['wall']<=p['seconds']
        out.append(dict(name=h,seed=seed,group=item['family'],shape=item['shape'],n=item['n'],dim=item['dim'],D=item['D'],
                tag=tag,goal=goal,rank=ground,pilot=q['init'][0],observed=observed,reached=int(complete),right=int(right),
                ok=int(success),false=int(complete and not right),exact=int(success and q['deterministic']),earliest=first,
                fixed=fixed,truth=truth,project=q['projections'],witness=witness,interrupted=q['unfinished'],pack=b,
                cost=1000*(q['wall']if success else p['seconds']),raw=1000*q['wall'],start=1000*q['init_wall'],
                lifted=sum(x[8]for x in q['log']),joins=sum(x[6]for x in q['log']),queries=sum(x[10]for x in q['log']),
                enabled=sum(x[1]for x in q['labels']),chains=sum(x[2]for x in q['labels']),skips=sum(x[3]for x in q['labels']),
                extended=sum(x[5]for x in q['labels']),job=g['job'],cpu=g['cpu'][0]))
    # No extra trials may alter the path through the first common complete prefix.
    a=traces['one'];b=traces['dimension']
    assert a['init']==b['init']
    matched=0
    for v,w in zip(a['log'],b['log']):
        if v[11] and w[11]:assert v[:-2]==w[:-2];matched+=1
        else:break
    for t in ('records','chains'):
        assert traces['pilot']['init']==traces[t]['init']
    full=0
    for rows in zip(*[traces[t]['log']for t in ('pilot','records','chains')]):
        if any(not x[11]for x in rows):break
        assert len({(*x[:6],x[12])for x in rows})==1
        full+=1
    return out,g,matched,full

def audit(nt=3):
    meta=json.load(open(L+'.json'));H={t['id']:t for t in meta};p=json.loads((root/'plan.json').read_bytes())
    S=sorted(set(z[1]for z in p['groups']))
    assert len(S)==3 and p['arms']==arms() and len(H)==len(meta)==len({t['rref_sha256'] for t in meta})==360
    assert Counter((v['family'],v['shape'])for v in meta)==Counter({(f,j):5 for f in FAMILIES for j in range(12)})
    assert len(p['groups'])==1080 and len(list(root.glob('*.json.gz')))==1080
    T={};records=[];place={};sha=set();pairs=triple=0
    with mp.Pool(nt) as pool:
        assert set(pool.map(readcase,meta))==set(H);print('360 input constructions verified',flush=True)
        a=[(i,H[h],s,order,{k:p[k]for k in p if k!='groups'})for i,(h,s,order) in enumerate(p['groups'])]
        for j,(out,g,count,full)in enumerate(pool.imap(one,a,chunksize=2)):
            if j%100==0:print('checked',j,flush=True)
            slot=g['job'],g['rank'];cpu=g['host'],g['cpu'][0]
            assert place.setdefault(slot,cpu)==cpu
            pairs+=count;triple+=full;sha.add(g['binary'])
            for q in out:
                k=q['name'],q['seed'],q['tag'];assert k not in T
                T[k]=q;records.append(q)
    for job in {v[0]for v in place}:
        used=[cpu for k,cpu in place.items()if k[0]==job]
        assert len(set(used))==len(used)
    assert len(sha)==1 and len(T)==14400
    print('verified',len(T),'witnesses',sum(t['witness']for t in records),'pairs',pairs,'triple',triple,'workers',len(place),'false',sum(x['false']for x in records))
    write(L+'-runs',records)
    return H,S,T
def report(H,S,T):
    A=arms();con=[]
    req=[('all','one','dimension'),('all','two','one'),('all','pick','one'),('all','best3','three'),('all','chains','pilot'),
        ('blocks','chains','pilot'),('blocks','chains','records'),('kernel','minPick','min1')]
    extra=[('all','three','one'),('all','pick','best3'),('all','pick','uniform3'),('all','chains','pick'),('all','chains','pairs'),
          ('all','quick','chains'),('all','records','pilot'),('blocks','pilot','pick'),('blocks','quick','chains'),
          ('mixed','quick','chains'),('mixed','quick','pick'),('mixed','pilot','pick'),('kernel','pick','one')]
    cases={'all':list(H),'kernel':[h for h in H if H[h]['space']=='kernel'],**{v:[h for h in H if H[h]['family']==v]for v in FAMILIES}}
    for g,a,b in req+extra:
        F=cases[g];y=np.array([[mean(T[h,s,method]['cost'] for s in S)for method in (a,b)]for h in F])
        x=y[:,0]-y[:,1]
        q=np.array([[mean(T[h,s,method]['project']for s in S)for method in(a,b)]for h in F])
        lo,hi=ci(np.stack([x,q[:,0]-q[:,1]],axis=1),[H[h]['family']+str(H[h]['shape'])for h in F],20000)
        note=dict(group=g,H=len(F),first=a,other=b,primary=int((g,a,b)in req),mean_ms=y[:,0].mean(),other_ms=y[:,1].mean(),diff_ms=x.mean(),
           lo=lo[0],hi=hi[0],proj=q[:,0].mean(),proj_other=q[:,1].mean(),proj_lo=lo[1],proj_hi=hi[1],
           wins=int(sum(x<0)),ties=int(sum(x==0)),losses=int(sum(x>0)))
        if note['primary']:note['p_sign']=sign(x)
        con.append(note)
    primary=con[:len(req)];mx=0.
    for j,row in enumerate(sorted(primary,key=lambda t:t['p_sign'])):
        mx=max(mx,min(1.,(8-j)*row['p_sign']));row['p_holm']=mx
    for q in primary:print(q['group'],q['first'],q['other'],*[round(q[v],6)for v in ('mean_ms','other_ms','lo','hi','wins','ties','losses','p_holm')])
    totals=[]
    for g,F in cases.items():
        for tag in A:
            R=[T[h,s,tag]for h in F if (h,S[0],tag)in T for s in S]
            if not R:continue
            rec=dict(group=g,tag=tag,N=len(R),**{t:sum(x[t]for x in R)for t in ('ok','reached','exact','false','interrupted','witness','right')},
             **{t:mean(x[t]for x in R)for t in ('project','cost','raw','start','pilot','observed','lifted','joins','queries','enabled','chains','skips')})
            rec.update(mid=median(x['cost']for x in R))
            totals.append(rec)
    write(L+'-totals',totals);write(L+'-primary',primary);write(L+'-contrasts',con)
if __name__=="__main__":report(*audit(int(sys.argv[1])if len(sys.argv)>1 else 3))
