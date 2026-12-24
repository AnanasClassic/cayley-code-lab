"""Read and audit old training groups only. The choice uses the predetermined tie-break."""
from matchplan import *
import panostats as pa
from stats import weight
from analysis import write
import statistics as st
def tune():
    pp,meta,ms,seeds,rows=pa.load('matchdev')
    assert set(ms)==set(grid(0)+grid(1))
    out=[];picks={}
    for d in range(2):
        options=[]
        for m in grid(d):
            r=[v for v in rows if v['method']==m]
            def mu(t):
                return st.mean(100*weight(x,t)/meta[x['name']]['n']for x in r)
            a,b=mu(1.15),mu(.5)
            opts=list(map(int,m[2:].split('-')))
            row=dict(method=m,queue=d,tau=opts[2],lanes=1<<opts[0],bits=opts[1],scale=opts[-2],
                primary=a,secondary=b,mean_weight=st.mean(weight(x,1.15) for x in r),bases=st.mean(v['counts']['bases']for v in r))
            options.append((a,b,m,row))
        options.sort(key=lambda x:x[:3]);picks[d]=options[0][2]
        for j,(_,_,m,a)in enumerate(options):
            a['rank']=j+1;out.append(a)
            if j<7 or m in (SP,L0):print(d,j+1,m,round(a['primary'],5),round(a['secondary'],5),round(a['bases']))
    write('matchdev-picks',out)
    dest=Path('tables/matchdev-winners.json')
    s=json.dumps(picks,indent=2)+'\n'
    if dest.exists():assert s==dest.read_text()
    dest.write_text(s)
if __name__=='__main__':tune()
