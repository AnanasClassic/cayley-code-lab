"""Audit and analyze frozen broad blind tests. Matrix-level paired inference."""
from pathlib import Path
import gzip,sys,os,json,hashlib,csv,collections,statistics
import numpy as np
from prepare import digest,canonical
from stats import META,weight,verify
from analysis import write
from pano_plan import PRIMARY
def load(label):
    dest=Path('results',label);p=json.loads((dest/'plan.json').read_bytes())
    a=json.load(open(label+'.json'));meta={x['id']:x for x in a};META.update(meta)
    assert len(a)==len(meta)==len({x['rref_sha256']for x in a})
    for name,x in meta.items():
        raw=Path('inputs',name+'.txt').read_bytes()
        assert digest(raw)==x['sha256'] and canonical(raw)==(x['n'],x['r'],x['rref_sha256'])
    files=list(dest.glob('*.json.gz'));cap=p['seconds']
    assert len(files)==len(p['groups'])
    methods=sorted(p['groups'][0][2]);seeds=sorted({g[1]for g in p['groups']})
    rows=[];seen=set();place={};sha=collections.defaultdict(set);count=0
    parent_coords={}
    # In a repetition extension the family names the *parent* code.
    # Verify parity in its distinct coordinates, and Hx in all coordinates.
    for name,a in meta.items():
        if a['family'] in ('self-dual','even','selforth') and a['params'].get('original') and a['params'].get('added'):
            import coveraudit
            n,_,g,c=coveraudit.gen(Path('inputs',name+'.txt').read_bytes())
            rep={v:i+1 for i,v in enumerate(c) if v}
            assert len(rep)==a['params']['original'] and 0 not in c
            parent_coords[name]=set(rep.values())
            assert all(sum((u>>(i-1))&1 for i in rep.values())%2==0 for u in g)
    for j,(name,seed,order) in enumerate(p['groups']):
        z=json.loads(gzip.decompress((dest/f'{j:05d}.json.gz').read_bytes()))
        assert (z['name'],z['seed'])==(name,seed) and name in meta
        assert order==[r['method'] for r in z['rows']] and sorted(order)==methods
        assert (name,seed) not in seen;seen.add((name,seed))
        assert len(z['cpu'])==1
        k=(z['slurm'],z['rank']);slot=(z['host'],z['cpu'][0]);assert place.setdefault(k,slot)==slot
        for b,u in z['binaries'].items():sha[b].add(u)
        a=meta[name]
        for r in z['rows']:
            verify(name,r['events']);count+=len(r['events'])
            assert r['wall']>0 and (r['wall']>=cap*.97 or r['events'][-1][1]==1)
            if 'bch_t'in a['params']:assert all(w>=2*a['params']['bch_t']+1 for t,w,s in r['events'])
            if name in parent_coords:
                v=parent_coords[name]
                assert all(len(v.intersection(s))%2==0 for t,w,s in r['events'])
            elif a['family']in ('self-dual','even'):assert all(w%2==0 for t,w,s in r['events'])
            r.update(name=name,seed=seed,job=k[0],cpu=slot[1]);rows.append(r)
    assert len(seen)==len(meta)*len(seeds)
    for job in {j for j,i in place}:
        units=[v for (j,i),v in place.items() if j==job]
        assert len(set(units))==len(units)
    assert all(len(x)==1 for x in sha.values())
    print('verified',label,len(meta),len(rows),count,'valid words',len(place),'workers',sorted(set(z['job']for z in rows)),'missing',sum(weight(r,cap)>meta[r['name']]['n'] for r in rows),flush=True)
    return p,meta,methods,seeds,rows
def ci(X,groups,B,seed=48231354):
    v=np.random.default_rng(seed);s=np.zeros((B,X.shape[1]))
    strata=collections.defaultdict(list)
    for i,h in enumerate(groups):strata[h].append(i)
    for ids in strata.values():
        w=v.multinomial(len(ids),[1/len(ids)]*len(ids),size=B)
        s+=w@X[ids]
    return np.percentile(s/len(X),[2.5,97.5],axis=0)
def sign(x,reps=200000,seed=73125519):
    x=x[np.abs(x)>1e-13]
    v=np.random.default_rng(seed);threshold=abs(x.sum())-1e-10;tail=0
    if len(x)<=19:
        a=np.array([0.])
        for val in x:a=np.r_[a+val,a-val]
        return float(np.mean(np.abs(a)>=threshold))
    for t in range(0,reps,10000):
        w=v.integers(2,size=(min(10000,reps-t),len(x)),dtype=np.int8)
        tail+=int(np.count_nonzero(np.abs(2*(w@x)-x.sum())>=threshold))
    return (tail+1)/(reps+1)
def summary(label,primary=None,other=None):
    p,meta,ms,seeds,rows=load(label);cap=p['seconds']
    primary=primary or p.get('main',PRIMARY);other=other or p.get('ref','degree')
    a,b=ms.index(primary),ms.index(other)
    names=sorted(meta);idx={name:i for i,name in enumerate(names)};N=len(names)
    lens=np.array([meta[h]['n']for h in names]);F=np.array([meta[h]['family']for h in names])
    groups={'all':np.ones(N,dtype=bool)}
    for x in dict.fromkeys(F):groups[x]=(F==x)
    groups['without-mix-sum']=~np.isin(F,['mixed-rows','direct-sum'])
    groups['dense-like']=~np.isin(F,['mixed-rows','direct-sum','permutations','irregular','swaps','qc-sparse'])
    groups['sparse-visible']=np.isin(F,['permutations','irregular','swaps','qc-sparse'])
    groups['rate-low']=np.array([meta[h]['k']/meta[h]['n']<.45 for h in names])
    groups['rate-high']=np.array([meta[h]['k']/meta[h]['n']>.55 for h in names])
    out=[];unit=[];keep=[];detail=[];leave=[]
    for t in (cap,.1,1.):
        mat=np.zeros((N,len(ms),len(seeds)),dtype=int)
        for r in rows:
            i=idx[r['name']];j=ms.index(r['method']);s=seeds.index(r['seed'])
            mat[i,j,s]=weight(r,t)
            if t==cap:
                parts=[z for z in r['counts'].get('record',[])if z[0]=='F'and z[1]=='u']
                feature=parts[0]if len(parts)==1 else None
                f=list(map(float,feature[2:]))if feature else []
                detail.append(dict(name=names[i],family=F[i],seed=r['seed'],n=lens[i],method=ms[j],job=r['job'],cpu=r['cpu'],weight=mat[i,j,s],first=r['events'][0][0]if r['events']else None,wall=r['wall'],overrun=max(0,r['wall']-cap),words=len(r['events']),bases=r['counts'].get('bases'),components=len(parts),is_sparse=f[0]if f else None,restored=f[1]if f else None,deg=f[3]if f else None,bp=f[4]if f else None))
        assert mat.min()>0
        W=mat.mean(axis=2);Q=100*W/lens[:,None];delta=(100*(mat[:,a:a+1]-mat)/lens[:,None,None]).mean(axis=2)
        D=mat[:,a:a+1].sum(axis=2)-mat.sum(axis=2)
        for i,h in enumerate(names):
            unit.append(dict(name=h,family=F[i],n=lens[i],k=meta[h]['k'],time=t,primary_pp=Q[i,a],baseline_pp=Q[i,b],delta_pp=delta[i,b],**dict(zip(ms,W[i]))))
        if t==cap:
            print('mean pp, raw weights, wins/ties/losses',flush=True)
            for g,B in groups.items():
                if B.sum():
                    x=delta[B,b];v=D[B,b]
                    print(g,len(x),round(Q[B,a].mean(),4),round(Q[B,b].mean(),4),round(x.mean(),5),round(W[B,a].mean(),3),round(W[B,b].mean(),3),*(int(np.sum(test))for test in (v<0,v==0,v>0)),flush=True)
            for g in sorted(set(F)):
                v=delta[F!=g,b]
                leave.append(dict(omit=g,n=len(v),delta_pp=v.mean(),wins=int((v<0).sum()),losses=int((v>0).sum())))
        for g,B in groups.items():
            if not B.sum():continue
            if t!=cap and g!='all':continue
            lo,hi=ci(delta[B],F[B],20000 if g=='all' and t==cap else 3000)
            for j,m in enumerate(ms):
                u=delta[B,j];v=D[B,j];z=mat[B,j];q=Q[B,j]
                key=dict(group=g,primary=primary,other=m,cap=t,H=len(v),starts=z.size,
                         mean_weight=W[B,j].mean(),mean_pp=q.mean(),delta_pp=u.mean(),lo=lo[j],hi=hi[j],median_pp=np.median(u),
                         diff_weight=(W[B,a]-W[B,j]).mean(),wins=int((v<0).sum()),ties=int((v==0).sum()),losses=int((v>0).sum()),
                         best3=z.min(axis=1).mean(),missing=int((z>lens[B,None]).sum()))
                if t==cap and g=='all'and j==b:
                    key.update(p_sign=sign(u));print('primary',key,flush=True)
                out.append(key)
    write(label+'-contrast',out);write(label+'-matrix',unit);write(label+'-runs',detail);write(label+'-leave',leave)
    for d in sorted([x for x in out if x['group']=='all'and x['cap']==cap],key=lambda x:x['mean_pp']):
        print(d['other'],round(d['mean_pp'],4),round(d['delta_pp'],4),round(d['lo'],4),round(d['hi'],4),d['wins'],d['ties'],d['losses'])
if __name__=='__main__':summary(*sys.argv[1:])
