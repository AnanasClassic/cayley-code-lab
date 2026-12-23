"""Independent operation counters and fixed-compute comparisons for POLHOLD."""
import numpy as np, json, statistics, collections
from pathlib import Path
from panostats import load,ci,sign,write,weight,digest
from polholdplan import MODES,SHAPES,GROUPS
from policytrain import DIMS
LABEL='polhold'
IMP='i-4-10-0-0'
def audit():
    p,H,ms,seeds,rows=load(LABEL);B=p['rounds'];wall=p['seconds']
    assert B==4096 and wall==4 and set(ms)==set(MODES)
    assert len(rows)==25200 and len(H)==300 and len(seeds)==3
    cells=collections.Counter((o['family'],o['J'],o['L'],o['z'])for o in H.values())
    assert cells=={(g,*t):3 for t in SHAPES for g in GROUPS}
    known={x['rref_sha256']for f in ('energetic','levelwork')for x in json.load(open(f+'.json'))}
    assert not any(v['rref_sha256']in known for v in H.values())
    f=Path('tables/poltrain-winners.json');modes=json.loads(f.read_text());sig=digest(f.read_bytes())
    initial={};moves={};HIT={};offsets={};recs=[];x={};checks=0
    for r in rows:
        h,s,m=r['name'],r['seed'],r['method'];key=(h,s)
        a=r['counts'];events=r['events'];k=H[h]['k'];M=min(k//2,256)
        summary=dict(name=h,seed=s,method=m,family=H[h]['family'],n=H[h]['n'],k=k,J=H[h]['J'],L=H[h]['L'],
                     wall=weight(r,wall),s1=weight(r,1.),return_s=r['wall'],job=r['job'],cpu=r['cpu'])
        us=[u for u in a.get('record',[])if u[0]=='U'];assert len(events)==len(us)
        history=[]
        for t,e in zip(us,events):
            _,time,w,d,b,n,*_=t;n=int(n);b=int(b)
            assert float(time)==e[0]and int(w)==e[1]
            assert n<=a['checks']and b<=a['bases']and(not history or n>history[-1][1])
            history.append((b,n,e[1],e[2]))
        start=[v for v in history if not v[0]];assert start and initial.setdefault(key,start)==start
        summary.update(initial=start[-1][2])
        if m!=IMP:
            j,g=m.split('-')
            assert a['chosen']==m and a['file']==sig and a['policy']==(modes[g]['id']if g in DIMS else '-')
            fixed=next(t for t in a['record']if t[:2]==['F','fixed'])
            ctr=dict(zip('bases proposals admissible swaps adds queries quick checks wt'.split(),map(int,fixed[2:-1])))
            mode,hit,empty,off=map(int,next(t[2:]for t in a['record']if t[:2]==['F','same']))
            assert mode==('hit','all','common').index(j)
            assert a['bases']>=ctr['bases']==B and a['checks']>=ctr['checks']
            assert ctr['proposals']==524160 and ctr['proposals']>=ctr['admissible']>=ctr['swaps']
            assert moves.setdefault((h,s,g),tuple(ctr[v]for v in ('admissible','swaps')))==(ctr['admissible'],ctr['swaps'])
            q=B*(k-M)*(k-M-1)//2;setup=k*(k+1)//2;c=ctr['checks']-setup
            assert q==ctr['quick']==ctr['queries'] and B*M*(M-1)//2==ctr['adds']
            if mode:
                assert q==c==hit+empty and HIT.setdefault((h,s,g),(hit,empty))==(hit,empty)
                assert a['checks']==setup+a['queries']and offsets.setdefault(key,off)==off
            assert all((b<=B)==(n<=ctr['checks'])for b,n,w,idx in history)
            assert min(w for b,n,w,idx in history if b<=B)==ctr['wt']
            checks+=1
            summary.update(**ctr,elapsed=float(fixed[-1]),calls=c,hit=hit,vacant=empty)
        recs.append(summary);x[h,s,m]=summary
    assert len(offsets)==900 and len(moves)==len(HIT)==8100
    print('validated',checks,'work records,',len(initial),'common starts,',len(moves),'matched walks',flush=True)
    write(LABEL+'-runs',recs)
    return H,seeds,x
def estimates(H,seeds,x):
    names=sorted(H);groups={'all':names,'J3':[],'J45':[],'J67':[],'J4+':[]}
    for h in names:
        v=H[h];J=v['J'];L=v['L']
        groups['J3' if J==3 else 'J45' if J<=5 else 'J67'].append(h)
        if J>=4:groups['J4+'].append(h)
        for g in [v['family'],f'J{J}L{L}']:groups.setdefault(g,[]).append(h)
    vals={};totals=[];out=[];matrix=[]
    direct=[('L','P'),('N','L'),('N','P'),('log','rich'),('P','rich'),('L','log'),('log','P'),
            ('log','S'),('N','log'),('N','T'),('N','S'),('N','corr'),('T','P'),('S','P'),
            ('T','log'),('S','rich'),('L','S'),('L','T'),('L','corr'),('corr','P'),('L','zero'),('N','zero')]
    for f in ('wt','wall','s1'):
        ms=[m for m in MODES if f!='wt'or m!=IMP]
        avg={m:np.array([[x[h,s,m][f]for s in seeds]for h in names])for m in ms}
        pairs=[(u+'-'+a,u+'-'+b)for u in ('all','common','hit')for a,b in direct]
        if f!='wt':
            jj=np.array([H[h]['J']for h in names])
            for a in [*DIMS,'rich','log','corr','zero']:
                avg['mix-'+a]=np.where(jj[:,None]<=3,avg[IMP],avg['hit-'+a])
                pairs.extend([('hit-'+a,IMP),('mix-'+a,IMP)])
            pairs.extend([('mix-'+a,'mix-'+b)for a,b in direct])
        cases=list(avg);raw=np.stack([avg[m]for m in cases],axis=1)
        means=raw.mean(axis=2)
        for i,h in enumerate(names):
            matrix.append(dict(name=h,metric=f,family=H[h]['family'],n=H[h]['n'],J=H[h]['J'],L=H[h]['L'],**dict(zip(cases,means[i]))))
        W=np.stack([(avg[a]-avg[b]).mean(axis=1) for a,b in pairs],axis=1)
        lens=np.array([H[h]['n']for h in names]);Q=100*W/lens[:,None]
        for g,hs in groups.items():
            if f=='s1' and g!='all':continue
            ix=[names.index(h)for h in hs]
            strata=[(H[h]['family'],H[h]['J'],H[h]['L']) for h in hs]
            B=20000 if g in ('all','J3','J45','J67','J4+')else 4000
            lo,hi=ci(np.hstack([Q[ix],W[ix]]),strata,B)
            for i,m in enumerate(cases):
                rec=dict(group=g,H=len(hs),metric=f,method=m,weight=means[ix,i].mean(),
                         pp=(100*means[ix,i]/lens[ix]).mean(),best3=raw[ix,i].min(axis=1).mean())
                if m in ms and m!=IMP:
                    u=[x[h,s,m]for h in hs for s in seeds]
                    rec.update(elapsed=statistics.mean(r['elapsed']for r in u),seconds=statistics.mean(r['return_s']for r in u),
                               calls=statistics.mean(r['calls']for r in u),accepted=statistics.mean(r['swaps']for r in u))
                totals.append(rec)
            for j,(a,b)in enumerate(pairs):
                w=W[ix,j];q=Q[ix,j];v=j+len(pairs)
                rec=dict(group=g,H=len(hs),metric=f,first=a,other=b,delta_pp=q.mean(),lo=lo[j],hi=hi[j],
                         diff=w.mean(),lo_raw=lo[v],hi_raw=hi[v],
                         mean_w=means[ix,cases.index(a)].mean(),other_w=means[ix,cases.index(b)].mean(),
                         wins=int(sum(w<0)),ties=int(sum(w==0)),losses=int(sum(w>0)))
                if g=='all'and f=='wt'and j<2:
                    rec['p_sign']=sign(q);vals[j]=rec
                out.append(rec)
                if g in ('all','J3','J45','J67')and ((j<7 and f=='wt')or(f=='wall'and a in ('hit-L','hit-N')and b in ('hit-L','hit-P',IMP))):
                    print(g,f,a,b,*(round(rec[k],4)for k in('delta_pp','lo','hi','diff','wins','ties','losses')),flush=True)
    small,large=sorted(vals.values(),key=lambda z:z['p_sign'])
    small['p_holm']=min(1.,2*small['p_sign']);large['p_holm']=max(small['p_holm'],large['p_sign'])
    print('confirmatory',[(q['first'],q['other'],q['p_sign'],q['p_holm'])for q in vals.values()])
    write(LABEL+'-matrix',matrix);write(LABEL+'-contrasts',out);write(LABEL+'-totals',totals)
if __name__=='__main__':estimates(*audit())
