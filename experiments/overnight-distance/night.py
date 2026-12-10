#!/usr/bin/env python3
"""One process per run. Only the evaluator reads reference distances."""
import os,sys,json,time,random,hashlib,subprocess,traceback,statistics as st,csv,math
from pathlib import Path
from collections import Counter,defaultdict
from concurrent.futures import ThreadPoolExecutor,as_completed
from functools import lru_cache
ROOT=Path(__file__).resolve().parent
os.chdir(ROOT)
META=json.loads(Path('meta.json').read_text())
OUT=Path(os.environ.get('OUT','results'))
OUT.mkdir(exist_ok=True,parents=True)
DEV='BZ_23 H-100 H-102 H-111 H-206 H-208 CT_32 CT_64 CT_96 CT_128 xu_16 PK_31 AJ_52 AJ_95 BZ_14 BZ_16 BZ_20 QR200'.split()
assert len(set(DEV))==18 and set(DEV)<=META.keys()
BASE=['rw0','rw5','rwAuto','full:1','full:2','full:3','stern:4:8','safe:3:3']
GRID=['full:'+str(p) for p in range(2,7)]+[f'inter:{p}:{l}:1' for p in range(2,7) for l in [2,3,4,5,6,8,10,12]]
DEFAULT=['full:2','inter:3:5:1','stern:4:8','vote:3:3:4:50']
RL=['td','greedy','hand','shuffle','frozen','q','ucb','uniform','joint','joint_uniform']
def unique(a):return list(dict.fromkeys(a))
def put(p,x):
 p=Path(p);p.parent.mkdir(parents=True,exist_ok=True)
 t=p.with_suffix('.tmp');t.write_text(json.dumps(x,ensure_ascii=False,sort_keys=True));t.replace(p)
def get(p):return json.loads(Path(p).read_text())
def key(x):return hashlib.sha256(json.dumps(x,sort_keys=True).encode()).hexdigest()[:20]
@lru_cache(None)
def matrix(name):
 h=Path('inputs',name+'.txt').read_text().splitlines()
 return len(h[0]),[int(s[::-1],2) for s in h]
def verify(name,w,ix):
 n,h=matrix(name)
 if not (w>0 and len(set(ix))==len(ix)==w and min(ix)>0 and max(ix)<=n):raise ValueError('bad support')
 x=sum(1<<(i-1) for i in ix)
 if any(bin(row&x).count('1')%2 for row in h):raise ValueError('nonzero syndrome')
 if META[name][2] and w<META[name][1]:raise ValueError('below exact reference')
def job(stage,name,m,seed,sec,arms=None):
 return dict(stage=stage,name=name,method=m,seed=seed,seconds=sec,arms=arms or [])
def run(j):
 name,m,sec,seed=(j[x] for x in ('name','method','seconds','seed'))
 folder=OUT/j['stage'];folder.mkdir(exist_ok=True)
 dest=folder/(key(j)+'.json')
 if dest.exists():
  try:
   z=get(dest)
   if z['job']==j and z['events']:
    for e in z['events']:verify(name,e['w'],e['ix'])
    return 'cached'
  except Exception:pass
 for attempt in range(2):
  tag=folder/(key(j)+'-'+str(time.time_ns()))
  log=str(tag)+'.log'
  try:
   if m.startswith('rw'):
    pairs={'rw0':0,'rw5':5,'rwAuto':-1}[m]
    cmd=['./rw','method=1','finH=inputs/'+name+'.mtx','steps=1000000000','wmin=1','wmax=0','threads=1','min_hits=0','seed='+str(seed),'pairs='+str(pairs),'rw_opt=0','debug=0','outC='+str(tag)+'.nz','timeout='+str(sec)]
   else:cmd=['./solver','inputs/'+name+'.txt',str(seed),str(sec),m,str(tag)+'.model',*j['arms']]
   with open(log,'w') as f:
    start=time.monotonic()
    subprocess.run(cmd,stdout=f,stderr=subprocess.STDOUT,env=dict(os.environ,NIGHT_CLOCK=str(start),OMP_NUM_THREADS='1'),timeout=sec+20,check=True)
   elapsed=time.monotonic()-start
   events=[];metrics=[];cost=0
   for line in Path(log).read_text().splitlines():
    a=line.split()
    if not a:continue
    if a[0]=='M':metrics.append(list(map(float,a[1:])))
    if a[0]!='W':continue
    t=float(a[1]);w=int(a[2]);ix=list(map(int,a[3:]))
    v=time.monotonic();verify(name,w,ix);cost+=time.monotonic()-v
    if not events or w<events[-1]['w']:events.append(dict(t=t+cost,w=w,ix=ix))
   if not events or events[0]['t']>sec:raise ValueError('no timely witness: '+Path(log).read_text()[-250:])
   if m in ('td','greedy','joint') and sec>=10 and not metrics[-1][-2]:raise ValueError('no training updates')
   put(dest,dict(job=j,events=events,metrics=metrics,wall=elapsed,log=log,host=os.uname().nodename,slurm=os.getenv('SLURM_JOB_ID'),attempt=attempt+1))
   return 'ok'
  except Exception:
   Path(str(tag)+'.error').write_text(traceback.format_exc())
   print('retry/error',j,traceback.format_exc()[-380:],flush=True)
 return 'failed'
def grid(stage,names,methods,reps,sec,seed,arms=None):
 tasks=[]
 for i in range(reps):
  ns=list(names);random.Random(seed+i).shuffle(ns)
  for n in ns:
   ms=unique(methods);random.Random(str(seed+i)+n).shuffle(ms)
   for m in ms:tasks.append(job(stage,n,m,seed+i,sec,arms if m in ['q','ucb','uniform','joint','joint_uniform'] else []))
 return tasks
def batch(stage,tasks):
 plan=OUT/(stage+'.plan')
 if plan.exists():tasks=get(plan)
 else:put(plan,tasks)
 counts=Counter();started=time.time()
 workers=int(os.getenv('SLURM_CPUS_PER_TASK','2'))
 print(stage,len(tasks),'jobs',workers,'workers',sum(j['seconds'] for j in tasks)/workers,'nominal seconds',flush=True)
 with ThreadPoolExecutor(workers) as pool:
  for i,f in enumerate(as_completed([pool.submit(run,j) for j in tasks]),1):
   try:counts[f.result()]+=1
   except Exception:traceback.print_exc();counts['failed']+=1
   if i<=3 or i%20==0 or i==len(tasks):
    status=dict(total=len(tasks),done=i,elapsed=time.time()-started,counts=dict(counts))
    put(OUT/(stage+'.status'),status);print(stage,status,flush=True)
 if counts['failed']:print('INCOMPLETE',stage,counts,flush=True)
def rows(*stages):
 for s in stages:
  for p in sorted((OUT/s).glob('*.json')):yield get(p)
def weight(z,t=None):
 return min((e['w'] for e in z['events'] if e['t']<=(t or z['job']['seconds'])),default=999)
def scores_for(stages,names,methods=None,at=None):
 # Common starts only. Matrix-level gap from best mean, divided by length.
 data=defaultdict(dict)
 for z in rows(*stages):
  j=z['job'];m=j['method']
  if j['name'] in names and (methods is None or m in methods):data[m][j['name'],j['seed']]=weight(z,at)
 if not data:return {}
 largest=max(map(len,data.values()))
 data={m:v for m,v in data.items() if len(v)>=.95*largest}
 common=set.intersection(*(set(v) for v in data.values()))
 if not common:return {}
 scores={}
 for m,v in data.items():
  g=defaultdict(list)
  for n,s in sorted(common):g[n].append(v[n,s]/matrix(n)[0])
  scores[m]=st.mean(st.mean(x) for x in g.values())
 return scores

def rank(stages,names,methods=None,at=None):
 scores=scores_for(stages,names,methods,at)
 return sorted(scores,key=lambda m:(scores[m],m))
def chooseC():
 ranked=rank(['B'],DEV)
 ps=unique([3]+[int(m.split(':')[1]) for m in ranked]+[2,4])[:3]
 methods=[]
 for p in ps:
  for l in [2,4,5,6,8,10,12]:methods.append(f'vote:{p}:{l}:4:50')
  for q in [1,2,4,8,16,32]:
   methods.extend([f'inter:{p}:3:{q}',f'union:{p}:3:{q}'])
   for keep in [10,25,50,100]:
    methods.extend([f'vote:{p}:3:{q}:{keep}',f'random:{p}:3:{q}:{keep}'])
 return methods
def panel():
 fixed=['BZ_23','H-100','H-111','QR200']
 g=defaultdict(list)
 for z in rows('A','B'):
  g[z['job']['name']].append(weight(z))
 return fixed+sorted(set(DEV)-set(fixed),key=lambda n:(-len(set(g[n])),n))[:4]
def select():
 ranked=rank(['C2'],DEV)
 arms=unique([m for m in ranked if not m.startswith('rw')][:5]+DEFAULT)
 return arms
def main(s):
 if s=='A':batch(s,grid(s,DEV,BASE,3,1,3100))
 if s=='B':batch(s,grid(s,DEV,GRID,3,1,3100))
 if s=='C':
  batch('C1',grid('C1',DEV,chooseC(),3,1,3100))
  ranked=rank(['B','C1'],DEV)
  # Retain leading configurations and representative controls for each family.
  reps=[m for f in ('inter','vote','random','union','full') for m in [v for v in ranked if v.startswith(f+':')][:2]]
  family=[]
  for group in sorted(set(META[n][0] for n in DEV)):
   family+=rank(['B','C1'],[n for n in DEV if META[n][0]==group])[:3]
  batch('C2',grid('C2',DEV,unique(ranked[:5]+family+reps+DEFAULT+['rw0','rw5','rwAuto','stern:4:8']),10,10,4200))
 if s=='DEF':
  arms=select();ns=panel()
  put(OUT/'selection.json',dict(arms=arms,panel=ns))
  batch(s,grid(s,ns,BASE+RL+arms[:2],5,300,5300,arms))
 if s=='G':
  sel=get(OUT/'selection.json') if (OUT/'selection.json').exists() else dict(arms=DEFAULT,panel=panel())
  arms=sel['arms'];ns=sel['panel']
  ranked=rank(['DEF'],ns,at=10)
  learned=next((m for m in ranked if m in ['td','greedy','q','joint']), 'joint')
  fixed=next((m for m in ranked if m not in RL),'rw5')
  hold=[n for n in META if n not in DEV]
  methods=unique(['rw0','rw5','rwAuto','stern:4:8',arms[0],fixed,learned,'td','q','joint'])
  batch('G',grid('G',hold,methods,3,10,6400,arms))
  long=rank(['DEF'],ns,at=300)
  put(OUT/'transfer.json',dict(short_order=ranked,long_order=long,methods=methods,holdout=hold))
  scores=scores_for(['DEF'],ns,at=300)
  if long and list(scores.values()).count(scores[long[0]])==1 and long[0] in ('td','greedy','joint','q'):
   batch('G300',grid('G300',[n for n in hold if n.startswith('fresh')][:12],[long[0],fixed,'rw5'],3,300,7500,arms))
 if s=='smoke':
  batch(s,grid(s,['H-100','BZ_23'],BASE+RL+['inter:6:5:2','vote:3:3:4:25','union:3:3:4'],1,1,2026,DEFAULT))
  assert len(list(rows(s)))==42
if __name__=='__main__':main(sys.argv[1])
