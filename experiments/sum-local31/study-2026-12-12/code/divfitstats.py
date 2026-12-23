from divfitplan import design
from divstats import load,weight,write
from statistics import mean
from pathlib import Path
import collections,json
def audit():
    p,H,M,S,rows=load("divfit")
    A=design();assert M==sorted(A.values())and len(S)==2 and len(H)==192 and p['seconds']==1.5
    R={m:k for k,m in A.items()}
    T=collections.defaultdict(list);Q=[];by=collections.defaultdict(list)
    for r in rows:
        n=r['name'];h=H[n];w=weight(r,p['seconds']);early=weight(r,.25)
        s=R[r['method']];target=h['target']
        if target is not None:assert w>=target
        assert w<=h['n'] and r['counts']['bases']>0
        a=[l for l in r['counts']['record']if l[0:2]==['F','route']]
        z=dict(tag=s,name=n,family=h['family'],seed=r['seed'],n=h['n'],k=h['k'],w=w,early=early,wall=r['wall'],score=100*w/h['n'],early_score=100*early/h['n'],
           first=r['events'][0][0],routes=len(a),choice=a[0][2] if len(a)==1 else 'split',
           via=int(a[0][-2])if len(a)==1 else -1,setup=sum(float(v[-1])for v in a[:1]),hits=int(target==w)if target else None)
        Q.append(z);T[s].append(z);by[h['family'],s].append(z)
    write('divfit-runs',Q)
    def row(s,cases):
        return dict(tag=s,primary=mean(r['score']for r in cases),early=mean(r['early_score']for r in cases),raw=mean(r['w']for r in cases),setup=mean(r['setup']for r in cases),active=sum(r['via']==4 for r in cases),restored=sum(r['via']==3 for r in cases),hits=sum((r['hits']or 0)for r in cases),method=A[s])
    Z=sorted([row(k,U)for k,U in T.items()],key=lambda v:(v['primary'],v['early'],v['tag']))
    assert len(Z)==len(T)==36 and len(by)==32*36
    write('divfit-rank',Z)
    write('divfit-groups',[dict(family=g,**row(k,U))for(g,k),U in sorted(by.items())])
    ret={g:[v['tag']for v in Z if v['tag'].startswith(g)][:2]for g in ('regular','whole','part')}
    assert all(len(z)==2 for z in ret.values())
    print(ret,flush=True)
    for group in ret:
        for v in [u for u in Z if u['tag'].startswith(group)][:3]:print(v['tag'],*[round(v[k],5)for k in ('primary','early','raw','setup','active','restored','hits')])
    Path('tables/divfit-winners.json').write_text(json.dumps(ret,indent=2)+'\n')
if __name__=="__main__":audit()
