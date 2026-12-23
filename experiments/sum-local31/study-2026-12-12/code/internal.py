"""Sensitivity to process and initialization costs. Raw solver clocks are secondary."""
import csv, json, statistics as st
from collections import defaultdict
from pathlib import Path
def run():
    report=[];alltimes=[]
    for label in ('stdzen','stdmac','zen','mac2'):
        standard=label.startswith('std')
        methods=['ix41','ix40','ix01','qrw30-auto','qrP0']if standard else ['bridge','hybrid','qrw30-auto','qrP0']
        info=defaultdict(list);nn={}
        for p in Path("results",label).glob('*.json'):
            a=json.loads(p.read_bytes())
            name=a['case' if standard else 'name'];method=a['mode' if standard else 'method']
            if method not in methods:continue
            assert a['done'if standard else 'finished']
            t=a['out' if standard else 'output'];w=a['wall']
            inner=json.loads(t)['wall_s']if method.startswith('qr')else float(t.splitlines()[-1].split()[-1])
            assert 0<inner<=w
            nn[name]=a['target'] if standard else a['cutoff']+2
            info[name,method].append((w,inner))
            alltimes.append(dict(label=label,name=name,d=nn[name],method=method,rep=a['rep'],wall=w,inner=inner,gap=w-inner))
        for group,names in [('all',list(nn)),('large',[k for k in nn if nn[k]>=(13 if standard else 24)])]:
            for typ in (0,1):
                def vec(m):return [st.median(v[typ] for v in info[k,m])for k in names]
                for m in methods:
                    x=vec(m);ref=vec("qrw30-auto");p0=vec('qrP0')
                    gap=[w-u for k in names for w,u in info[k,m]]
                    assert len(gap)==3*len(names)
                    row=dict(dataset=label,subset=group,timer=['wall','inner'][typ],n=len(names),method=m,total=sum(x),vsauto=st.geometric_mean(ref)/st.geometric_mean(x),win=sum(a<b for a,b in zip(x,ref)),vsP0=st.geometric_mean(p0)/st.geometric_mean(x),winP0=sum(a<b for a,b in zip(x,p0)),gap_ms=1000*st.median(gap))
                    report.append(row)
                    if m==methods[0]:print(label,group,row['timer'],len(x),round(sum(x),4),round(sum(ref),4),round(row['vsauto'],3),row['win'],row['winP0'])
    for p,d in [('internal',report),('internal-raw',alltimes)]:
        with open('tables/'+p+'.csv','w',newline='')as f:
            w=csv.DictWriter(f,fieldnames=d[0]);w.writeheader();w.writerows(d)
if __name__=="__main__":run()
