from matfitplan import arms,C
from divstats import load,weight,write
from statistics import mean
from pathlib import Path
from collections import defaultdict,Counter
import json
def audit():
    p,H,M,S,rows=load('matfit')
    A=arms()
    assert M==sorted(A.values())and S==[98210541,98210542] and len(H)==144 and p['seconds']==15
    assert sorted(Counter(v['family']for v in H.values()).values())==[9]*16
    R={m:k for k,m in A.items()}
    T=defaultdict(list);Q=[];by=defaultdict(list)
    for r in rows:
        n=r['name'];h=H[n];w=weight(r,15);s=R[r['method']]
        assert w<=h['n']+1 and r['counts']['bases']>0
        a=[l for l in r['counts']['record']if l[0:2]==['F','route']]
        geo=[x for x in a if x[2].startswith('m-')]
        assert a
        if s.startswith('prior'):assert not geo
        if geo:assert all(x[2]==r['method'].split('|')[1] for x in geo)
        z=dict(tag=s,name=n,family=h['family'],seed=r['seed'],n=h['n'],k=h['k'],w=w,wall=r['wall'],
               t15=100*w/h['n'],t10=100*weight(r,10)/h['n'],t5=100*weight(r,5)/h['n'],
               first=r['events'][0][0],routes=len(a),choice=a[0][2] if len(a)==1 else 'split',
               via=int(a[0][-2])if len(a)==1 else -1,setup=float(a[0][-1]),geo=int(bool(geo)),
               bases=r['counts']['bases'],checks=r['counts']['checks'])
        Q.append(z);T[s].append(z);by[h['family'],s].append(z)
    write('matfit-runs',Q)
    def row(s,cases):
        return dict(tag=s,**{k:mean(r[k]for r in cases)for k in ('t15','t10','t5','w','setup','first','bases','checks')},
                    active=sum(r['geo']for r in cases),total=len(cases),method=A[s])
    Z=sorted([row(k,U)for k,U in T.items()],key=lambda v:(v['t15'],v['t10'],v['t5'],v['tag']))
    assert len(Z)==len(T)==60 and len(by)==16*60 and len(Q)==17280
    write('matfit-rank',Z)
    write('matfit-groups',[dict(family=g,**row(k,U))for(g,k),U in sorted(by.items())])
    ret={g:[v['tag']for v in Z if v['tag'].startswith(g)]for g in C}
    assert all(len(z)==12 for z in ret.values())
    for group in ret:
        for v in [u for u in Z if u['tag'].startswith(group)][:3]:print(v['tag'],*[round(v[k],5)for k in ('t15','t10','t5','w','setup','active')])
    dst=Path('tables/matfit-winners.json');blob=json.dumps(ret,indent=2)+'\n'
    if dst.exists():assert dst.read_text()==blob
    else:dst.write_text(blob)
if __name__=="__main__":audit()
