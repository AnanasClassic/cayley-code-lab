"""Read-only with respect to results. Regenerate summaries safely while jobs run."""
from night import *
import argparse
parser=argparse.ArgumentParser()
parser.add_argument('--status',action='store_true')
args=parser.parse_args()
plans=sorted(OUT.glob('*.plan'))
for p in plans:
 tasks=get(p);folder=OUT/p.stem
 print('%-7s %5d / %-5d   error logs %d'%(p.stem,len(list(folder.glob('*.json'))),len(tasks),len(list(folder.glob('*.error')))))
print('syndrome',len(list((OUT/'syndrome').glob('*.json'))),'/ 192')
if args.status:sys.exit()
dest=OUT/'report';dest.mkdir(exist_ok=True)
groups=defaultdict(list);missing=[];records=[];paired=defaultdict(dict)
for p in plans:
 for j in get(p):
  f=OUT/p.stem/(key(j)+'.json')
  if not f.exists():missing.append(j);continue
  z=get(f);assert z['job']==j
  n,m=j['name'],j['method'];group,ref,exact=META[n]
  for e in z['events']:verify(n,e['w'],e['ix'])
  for sec in sorted(set([j['seconds']]+[s for s in [1,10,60,300] if s<j['seconds']])):
   w=weight(z,sec);hits=[e['t'] for e in z['events'] if ref and e['w']<=ref and e['t']<=sec]
   kind='exact' if exact else ('bound' if ref else 'unknown')
   rec=dict(stage=p.stem,code=n,family=group,target_type=kind,reference=ref,method=m,seed=j['seed'],budget=sec,weight=w if w<999 else None,hit=int(bool(hits)) if ref else None,first_hit=min(hits,default=None),run_wall=z['wall'],last_observed_updates=max((v[-2] for v in z['metrics'] if v[0]<=sec),default=None),run_id=key(j))
   records.append(rec);groups[p.stem,group,kind,m,sec].append(rec)
   if p.stem in ('DEF','G','G300'):paired[p.stem,group,sec,n,j['seed']][m]=w
def write(name,items):
 p=dest/(name+'.csv');tmp=p.with_suffix('.tmp')
 with tmp.open('w',newline='') as f:
  if items:
   w=csv.DictWriter(f,fieldnames=items[0]);w.writeheader();w.writerows(items)
 tmp.replace(p)
write('runs',records);put(dest/'missing.json',missing)
summary=[]
for (s,g,t,m,b),xs in sorted(groups.items()):
 v=[x['weight'] for x in xs if x['weight'] is not None];h=[x['first_hit'] for x in xs if x['first_hit'] is not None]
 summary.append(dict(stage=s,family=g,target=t,method=m,budget=b,runs=len(xs),answers=len(v),hits=len(h) if t!='unknown' else None,median_first_hit_among_hits=st.median(h) if h else None,mean_weight=st.mean(v) if v else None))
write('summary',summary)
delta=defaultdict(lambda:defaultdict(list))
for (s,g,b,n,seed),v in paired.items():
 if 'rw5' not in v or v['rw5']==999:continue
 for m,w in v.items():
  if m!='rw5' and w!=999:delta[s,g,b,m][n].append(w-v['rw5'])
rng=random.Random(347);diff=[]
for (s,g,b,m),d in sorted(delta.items()):
 pools=list(d.values());v=sum(pools,[])
 samples=sorted(st.mean(st.mean(rng.choices(a,k=len(a))) for a in rng.choices(pools,k=len(pools))) for _ in range(1000)) if len(d)>1 else []
 diff.append(dict(stage=s,family=g,budget=b,method=m,codes=len(d),pairs=len(v),wins=sum(x<0 for x in v),ties=v.count(0),losses=sum(x>0 for x in v),mean_delta_vs_rw5=st.mean(map(st.mean,pools)),lo95=samples[24] if samples else None,hi95=samples[974] if samples else None))
write('paired',diff)
aux=[]
for p in sorted((OUT/'syndrome').glob('*.json')):
 z=get(p);aux.append({k:z[k] for k in ['name','seed','method','planted','weight']})
write('syndrome',aux)
print('Verified',len(records),'checkpoint rows, missing',len(missing),'reports in',dest)
# Rankings compare configurations at common matrix/seed pairs only.
orders={}
standings=[]
for s in [p.stem for p in plans]:
 names=sorted({x['code'] for x in records if x['stage']==s})
 if not names:continue
 orders[s]={}
 for family in ['all']+sorted({META[n][0] for n in names}):
  panel=[n for n in names if family=='all' or META[n][0]==family]
  scores=scores_for([s],panel)
  ordered=sorted(scores,key=lambda m:(scores[m],m))
  orders[s][family]=ordered
  for m in ordered:
   standings.append(dict(stage=s,family=family,rank=1+sum(x<scores[m] for x in scores.values()),method=m,mean_relative_weight=scores[m]))
write('standings',standings)
put(dest/'ranking.json',orders)
