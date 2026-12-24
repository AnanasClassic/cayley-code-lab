from qpanel import *
from collections import Counter
import statistics as st
from datetime import datetime,timezone,timedelta
out=P('../../outputs/01a26aa1-a19a-7463-afc2-89b6839760a7')
root=P('../tmp/snapnow');d=root/'results/web171'
H={r['id']:r for r in json.load(open('ghcheck/benchmarks.json'))}
pl=json.load(open(d/'plan.json'));sha=digest((d/'plan.json').read_bytes());assert sha==digest(P('results/web171/plan.json').read_bytes())
G=[];A=[]
for f in sorted(d.glob('*.gz')):
 j=int(f.name.split('.')[0]);i,s,ms=pl['groups'][j];x=json.load(gzip.open(f));h=H[i]
 assert (x['name'],x['seed'],x['plan_sha'])==(i,s,sha)
 a={r['method']:r['events'] for r in x['rows']};assert list(a)==ms[:len(a)]
 for e in x['rows']: verify(dict(id=i,n=h['n'],sha256=h['H_sha256']),P('ghcheck/H',i+'.txt').read_bytes(),e['events'],e['wall'])
 A.append((i,s,a))
 if len(a)==len(ms) and s==2081024:G.append((i,s,a))
def hit(i,a,m):return next((t for t,w,_ in a[m]if t<=120 and w<=H[i]['reference']),float('inf'))
def best(a,m,t=120):return min((w for u,w,_ in a[m]if u<=t),default=None)
M=['local','QDistEvol','QDistRndMW','BP-OSD','Sisyphus','rw0','rw5','rwA0','rwAuto','part','SD','SUM','MLP']
E=[x for x in G if H[x[0]]['exact']]
if __name__=='__main__':
 print(len(G),len(A),len(E),Counter((H[i]['group'],H[i]['exact'])for i,s,a in G),len(set(i for i,s,a in G)),sum(len(a)for i,s,a in A))
 for m in M:
  print(m,[sum(hit(i,a,m)<=t for i,s,a in E)for t in [.001,.01,.1,1,10,120]],sum(min(120,hit(i,a,m))for i,s,a in E))
 for i,s,a in G:
  if len(set(best(a,m)for m in M))>1 or not H[i]['exact']:print(i,H[i]['reference'],[best(a,m)for m in M])
