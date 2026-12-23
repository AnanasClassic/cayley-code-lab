"""Independent per-start and per-matrix analysis, no access to a reference answer."""
import sys,math,gzip,json,collections,csv,hashlib
from pathlib import Path
C=collections.Counter
P=Path
def dump(p,t):
    assert t,p
    with P(p).open('w',newline='')as f:
        d=csv.DictWriter(f,fieldnames=t[0].keys());d.writeheader();d.writerows(t)
def digest(b):return hashlib.sha256(b).hexdigest()
def verify(h,data,events,wall):
    # Bit j-1 (position j) corresponds to the j-th printed bit.
    assert 0<wall<1e6
    m=h['n']+1;p=-1.
    for t,w,s in events:
        assert 0<=t<=wall+.00002 and p<=t and 0<w<m and len(s)==len(set(s))==w
        assert min(s)>=1 and max(s)<=h['n']
        v=sum(1<<(h['n']-j)for j in s)
        assert v.bit_count()==w and all((v&u).bit_count()%2==0 for u in data),h['id']
        p,m=t,w
    return True
def load(label,limit=0):
    root=P('results',label);src=(root/'plan.json').read_bytes();plan=json.loads(src)
    full=len(plan['groups']);S=plan['seeds'];T=plan['seconds'];tags=list(plan['methods'])
    A=json.load(open(label+'.json'));a={r['id']:r for r in A}
    assert len(a)==len(A)==len(set(h['rref_sha256']for h in A))
    assert C((x[0],x[1]) for x in plan['groups'])==C((i,s)for i in a for s in S)
    no=limit or full
    if label=='sealed':
        assert no==full and len(list(root.glob("*.json.gz")))==full,'wait for the entire sealed series'
    if no<full:assert no%(plan['families']*len(S))==0
    assert 0<no<=full
    HH={};info={};records=[];placements={};PINS={};K={};parts=C();allocs=C()
    for j,(i,s,order) in enumerate(plan['groups'][:no]):
        name=root/f'{j:05d}.json.gz'
        item=json.loads(gzip.decompress(name.read_bytes()))
        assert item['plan_sha']==digest(src) and item['seed']==s and item['name']==i and [x['method']for x in item['rows']]==order
        assert set(order)==set(m for m in plan['methods'] if s==S[0]or m not in ('GEStim','CCStim','UEStim'))
        assert len(order)==len(set(order))
        if i not in HH:
            h=a[i];raw=P(plan['input'],i+'.txt').read_bytes()
            assert digest(raw)==h['sha256']
            from prepare import canonical
            assert canonical(raw)==(h['n'],h['n']-h['k'],h['rref_sha256'])
            HH[i]=[int(r,2)for r in raw.splitlines()];info[i]=h
        h=info[i];runs=set()
        for u in item['rows']:
            v=u.get('placement',item)
            sig=(v['slurm'],v['allocation'])
            assert v['plan_sha']==digest(src)
            key=tuple(sorted(v['binaries'].items()))
            assert K.setdefault(sig,key)==key
            pin=(v['host'],v['cpu'][0])
            assert len(v['cpu'])==1 and j%v['tasks']==v['rank']
            assert placements.setdefault((sig,v['rank']),pin)==pin
            assert PINS.setdefault((sig,pin),v['rank'])==v['rank']
            runs.add(sig);allocs[str(sig)]+=1
            m=u['method'];e=u['events'];w=u['wall']
            verify(h,HH[i],e,w)
            accepted=[r for r in e if r[0]<=T]
            assert u['on_time']==len(accepted)
            if w<.95*T and m not in ('GEStim','CCStim','UEStim'):
                assert (h['k']<=20 and m in ('local','part','whole','support')) or (e and e[-1][1]<=2),(i,m,w,T)
            records.append(dict(name=i,family=h['family'],group=h.get('block',h['family']),n=h['n'],k=h['k'],seed=s,
                method=m,job=v['slurm'],allocation=v['allocation'],host=pin[0],cpu=pin[1],order=order.index(m),
                wall=w,events=e,checks=u['counts'].get('checks'),trials=u['counts'].get('trials'),
                improvements=len(e),late=len(e)-len(accepted),first=accepted[0][0]if accepted else None,
                end=accepted[-1][0]if accepted else None,weight=accepted[-1][1]if accepted else None))
        parts[len(runs)]+=1
    assert len(records)==len({(r['name'],r['seed'],r['method'])for r in records})
    assert len(info)*len(S)==no
    if 'families'in plan:assert len(set(C(h['family']for h in info.values()).values()))==1
    print(label,len(info),'H',len(set(h['family']for h in info.values())),'families',len(records),'trials',sum(o['improvements']for o in records),'verified supports')
    print('slots',len(placements),'allocs',dict(allocs),'pairs by allocations',parts)
    print('max wall',max(r['wall']for r in records),'late',sum(r['late']for r in records),'misses',C(u['method']for u in records if not u['weight']))
    return plan,info,records
def weight(r,t):
    return next((w for q,w,s in reversed(r['events'])if q<=t),None)
def metric(ix,a,b):
    # a,b are integral sums of returned weights over starts or explicit penalties.
    w=sum(a[i]<b[i]for i in ix);l=sum(a[i]>b[i]for i in ix);n=len(ix);eq=n-w-l
    meanA=sum(a[i]for i in ix)/n if n else None
    meanB=sum(b[i]for i in ix)/n if n else None
    return n,meanA,meanB,None if not n else sum(a[i]-b[i]for i in ix)/n,w,l,eq
def grid(plan,info,R,t):
    ns=len(plan['seeds']);M=list(plan['methods']);A={m:{} for m in M};miss={m:C()for m in M}
    raw={m:{} for m in M}
    for r in R:
        i=r['name'];s=r['seed'];m=r['method'];v=weight(r,t)
        if v is None:miss[m][i]+=1
        raw[m][i,s]=v if v else r['n']+1
    for m in M:
        ss=plan['seeds'] if m not in ('GEStim','CCStim','UEStim')else plan['seeds'][:1]
        A[m]={i:sum(raw[m][i,s]for s in ss)*(ns//len(ss))for i in info}
    return A,miss,raw
def contrast(plan,info,R,t,extra=False):
    ns=len(plan['seeds']);M=list(plan['methods']);A,miss,raw=grid(plan,info,R,t)
    pairs=[('local',v)for v in M if v!='local']
    if extra:pairs+=[('MLP','SUM')]
    rows=[]
    for f in ['all',*sorted(set(h.get('block',h['family'])for h in info.values()))]:
        I=[i for i in info if f=='all'or info[i].get('block',info[i]['family'])==f]
        common=[i for i in I if all(not miss[m][i]for m in M)]
        for m,g in pairs:
            use=[i for i in I if not miss[m][i] and not miss[g][i]]
            V=[(i,s)for i in use for s in plan['seeds']if (i,s)in raw[m] and(i,s)in raw[g]]
            z=metric(V,raw[m],raw[g])
            out=dict(seconds=t,group=f,method=m,other=g,H=len(I),starts=ns,
                     missing_ours=sum(miss[m][i]for i in I),missing_other=sum(miss[g][i]for i in I))
            for ix,pref in [(use,''),(I,'penalty_'),(common,'common_')]:
                n,a,b,d,w,l,e=metric(ix,A[m],A[g])
                out.update({pref+k:v for k,v in zip(['paired','our_mean','other_mean','delta','abs_delta','wins','losses','ties'],
                          (n,None if a is None else a/ns,None if b is None else b/ns,None if d is None else d/ns,None if d is None else abs(d)/ns,w,l,e))})
            out.update(wins_run=z[4],losses_run=z[5],ties_run=z[6],delta_pp=100*sum((A[m][i]-A[g][i])/info[i]['n'] for i in I)/len(I)/ns)
            if g in ('GEStim','CCStim','UEStim'):out.update(wins_run=None,losses_run=None,ties_run=None)
            rows.append(out)
    return rows
def stats(label,plan,info,R,rows,full):
    import numpy as np
    keys=list(info);T=plan['seconds'];A,_,_=grid(plan,info,R,T)
    focus=[r for r in rows if r['seconds']==T and r['group']=='all']
    pairs=[(z['method'],z['other'])for z in focus]
    M=np.array([[A[m][i]-A[b][i]for m,b in pairs]for i in keys],dtype=float)/len(plan['seeds'])
    g=collections.defaultdict(list)
    for j,i in enumerate(keys):g[info[i]['family']].append(j)
    r=np.random.default_rng(576692)
    draws=np.zeros((20000,len(pairs)))
    for f in sorted(g):
        ix=g[f];L=len(ix)
        draws+=r.multinomial(L,[1/L]*L,size=20000)@M[ix]
    draws/=len(keys)
    ci=np.percentile(draws,[2.5,97.5],axis=0)
    # additional cluster sensitivity for equally represented families
    eq=len(set(map(len,g.values())))==1
    if eq:
        grouped=np.array([M[v].mean(axis=0)for v in g.values()]);L=len(grouped)
        ciF=np.percentile(r.multinomial(L,[1/L]*L,size=20000)@grouped/L,[2.5,97.5],axis=0)
    pre=full and label in ('sealed','common48')
    if pre:
        # Simultaneous sign flips, paired by matrix. Same flips used in each column.
        th=np.abs(M.sum(axis=0))-1e-10
        cnt=np.zeros(len(pairs))
        for t in range(100):
            flips=r.integers(2,size=(2000,len(M)),dtype=np.int8)
            cnt+=(np.abs((2*flips-1)@M)>=th).sum(axis=0)
        ps=(cnt+1)/200001
        for j in range(len(pairs)):
            vals=M[:,j][M[:,j]!=0]
            if len(vals)<=19:
                a=np.array([0.])
                for v in vals:a=np.r_[a+v,a-v]
                ps[j]=np.mean(np.abs(a)>=th[j])
        adj=ps.copy();v=0.
        for j,i in enumerate(np.argsort(ps)):
            v=max(v,min(1.,ps[i]*(len(ps)-j)));adj[i]=v
    out=[]
    for j,x in enumerate(focus):
        assert abs(M[:,j].mean()-x['penalty_delta'])<1e-9
        z=dict(**x,penalty_lo=ci[0,j],penalty_hi=ci[1,j],
             families_lo=ciF[0,j] if eq else None,families_hi=ciF[1,j] if eq else None,
             p=ps[j]if pre else None,p_holm=adj[j]if pre else None)
        out.append(z)
    return out
def analyze(label,limit=0):
    plan,H,R=load(label,limit);t=plan["seconds"];tag=label+('-partial'if limit else '')
    gridtime=[u for u in [.01,.03,.1,.3,1,3,5,10,15,30,60,90,120,300,600,900,1200,1800]if u<=t]
    assert gridtime[-1]==t
    table=[{**{k:v for k,v in r.items()if k!='events'},**{'w'+str(u):weight(r,u)for u in gridtime}}for r in R]
    dump('tables/'+tag+'-runs.csv',table)
    out=[z for u in gridtime for z in contrast(plan,H,R,u,label=='sealed')]
    dump('tables/'+tag+'-curves.csv',out)
    main=stats(label,plan,H,R,out,not limit)
    dump('tables/'+tag+'-main.csv',main)
    for x in main:
        n=lambda k:'NA' if x[k] is None else '%.4f'%x[k]
        print(x['method'],x['other'],x['paired'],n('our_mean'),n('other_mean'),n('delta'),x['wins'],x['losses'],x['ties'],x['missing_other'],n('p_holm'))
    return plan,H,R,main
if __name__=="__main__":analyze(sys.argv[1],int(sys.argv[2])if len(sys.argv)>2 else 0)
