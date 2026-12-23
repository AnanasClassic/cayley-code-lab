import tarfile,json,collections,statistics as st
from pathlib import Path
ref={x['id']:x for x in json.load(open('ghcheck/benchmarks.json'))}
d=collections.defaultdict(dict)
with tarfile.open('rc14/web193321.tgz')as f:
 for r in f:
  a=json.load(f.extractfile(r));i=a['id'];m=a['m'];goal=ref[i]['reference']
  if not ref[i]['exact']:continue
  h=Path('ghcheck/H',i+'.txt').read_bytes().splitlines()
  for t,w,cols in a['events']:
   assert w>=goal and w==len(set(cols))==len(cols) and all(sum(row[j-1]==49 for j in cols)%2==0 for row in h)
  d[i,a['seed']][m]=next((t for t,w,_ in a['events']if w==goal),float('inf'))
rows=json.load(open('../tmp/phase14.json'))
for u in ('all','early','late'):
 sub=[(d[i,s],qt)for i,s,b,qt in rows if qt and (u=='all' or (u=='early')==bool(b))]
 print(u,len(sub))
 for m in ['SUM','SD','QDistEvol','qfast','SUM.cold']:
  tt=[qt if m=='qfast'else a[m] for a,qt in sub];print(m, round(1000*st.median(tt),4),sum(t<=.001 for t in tt),sum(t<=.01 for t in tt),sum(a['SUM']<t for (a,_),t in zip(sub,tt)))
print('all 153',[(m,sum(a[m]<=1 for a in d.values())) for m in ['SUM','local','QDistEvol']])
