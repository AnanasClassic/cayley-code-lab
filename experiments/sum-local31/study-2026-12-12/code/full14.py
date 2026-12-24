from earlynew import *
from collections import defaultdict
D=defaultdict(list)
for i,s,a in G:D[i].append(a)
assert len(D)==171 and len(E)==459
def compare(m,D,t=120):
 ds=[sum(best(a,'local',t)-best(a,m,t)for a in arr)/len(arr)for arr in D.values()if all(best(a,m,t) and best(a,'local',t) for a in arr)]
 return [sum(x<0 for x in ds),ds.count(0),sum(x>0 for x in ds),round(st.mean(ds),3)]
R={}
for f in sorted((root/'results/scale360').glob('*.json.gz')):
 x=json.load(gzip.open(f));R[x['name']]=[{r['method']:r['events'] for r in x['rows']}]
if __name__=='__main__':
 for m in M:
  print(m,[sum(hit(i,a,m)<=t for i,s,a in E)for t in [.01,.1,1,10,120]],compare(m,D),compare(m,R)if m in next(iter(R.values()))[0] else '')
 print([(i,[best(a,'local')for a in arr],H[i]['reference'])for i,arr in D.items() if H[i]['exact']and any(hit(i,a,'local')>120 for a in arr)])
 print(Counter(i.split('-')[1] for i in R))
