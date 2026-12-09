"""Held-out syndrome probes. A fresh learner per query, no reuse or reference lookup."""
from night import *
def queries():
 for name in ['H-100','BZ_23','PK_31','QR200','CT_64','BZ_14','H-111','AJ_52']:
  n,h=matrix(name)
  for seed in range(8):
   w=4+seed%2
   e=sum(1<<j for j in random.Random(90100+seed).sample(range(n),w))
   syn=''.join(str(bin(v&e).count('1')%2) for v in h)
   for method in ('hand','td','shuffle'):yield name,seed,method,syn,w
def probe(task):
 name,seed,m,syn,w=task
 p=OUT/'syndrome'/key(task);p.parent.mkdir(exist_ok=True)
 if p.with_suffix('.json').exists():return True
 for attempt in range(2):
  try:
   t=time.monotonic()
   out=subprocess.check_output(['./solver','inputs/'+name+'.txt',str(90100+seed),'2',m,str(p)+'.model'],env=dict(os.environ,SYNDROME=syn,NIGHT_CLOCK=str(t)),text=True,timeout=12)
   n,h=matrix(name);events=[]
   for line in out.splitlines():
    a=line.split()
    if a[0]!='W':continue
    ix=list(map(int,a[3:]));v=sum(1<<(i-1) for i in ix)
    assert len(ix)==len(set(ix))==int(a[2]) and v.bit_length()<=n
    assert ''.join(str(bin(row&v).count('1')%2) for row in h)==syn
    if float(a[1])<=2:events.append((float(a[1]),ix))
   assert events
   put(p.with_suffix('.json'),dict(name=name,seed=seed,method=m,syndrome=syn,planted=w,events=events,weight=len(events[-1][1])))
   return True
  except Exception:p.with_suffix('.error').write_text(traceback.format_exc())
 return False
def audit(n):
 p=OUT/'retention'/(n+'.csv');p.parent.mkdir(exist_ok=True)
 if p.exists():return True
 for i in range(2):
  try:
   tmp=p.with_suffix('.tmp')
   with tmp.open('w') as f:subprocess.run(['./diagnosis','inputs/'+n+'.txt'],stdout=f,check=True,timeout=180)
   tmp.replace(p);return True
  except Exception:p.with_suffix('.error').write_text(traceback.format_exc())
 return False
if __name__=='__main__':
 with ThreadPoolExecutor(int(os.getenv('SLURM_CPUS_PER_TASK','2'))) as pool:
  print(Counter(pool.map(audit,DEV)))
  print(Counter(pool.map(probe,queries())))
