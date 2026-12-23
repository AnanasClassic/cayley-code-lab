from bandstats import verify
import circaudit as app
from panostats import write
from pathlib import Path
import math,json,csv,collections
def main():
    rows=verify("refine",app)
    m=collections.defaultdict(list)
    for label in ('distance2','xhold','orbitrep','cyclehold'):
        for r in csv.DictReader(open('tables/'+label+'-rows.csv')):
            if not r['reference']:m[r['name']].append(r)
    out=[]
    for h,v in m.items():
        u=[x for x in rows if x['name']==h]
        assert len(u)==2
        oldL=max(int(x['lower'])for x in v)
        oldU=min(int(x['d'])for x in v if int(x['d'])>0)
        newL=max(oldL,*[x['lower']for x in u])
        newU=min(oldU,*[x['d'] for x in u])
        assert oldL<=newL<=newU<=oldU
        q=dict(name=h,n=u[0]['n'],k=u[0]['k'],family=u[0]['family'],beforeL=oldL,beforeU=oldU,lower=newL,upper=newU,
               exact=int(newL==newU),proofs=sum(v['solved']for v in u),seconds=min(v['time']for v in u))
        print(q,flush=True);out.append(q)
    write('refine-proof',out)
if __name__=='__main__':main()
