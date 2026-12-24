import compareall
from qpanel import *
import qwarm,multiprocessing as mp,traceback,fcntl
ctx=mp.get_context('fork')
root=P('build').absolute()
def save(p,r):
 tmp=p.with_suffix('.tmp')
 tmp.write_bytes(gzip.compress(json.dumps(r,separators=(',',':')).encode(),compresslevel=4))
 tmp.replace(p)
def worker(cpu,queue,label):
 os.sched_setaffinity(0,{cpu})
 d,pl,meta=getplan(label)
 base=dict(cpu=[cpu],host=socket.gethostname(),rank=cpu,slurm='immers-v1',allocation='common-v1',tasks=32,binaries=binaries,warmup_info=info,plan_sha=digest((d/'plan.json').read_bytes()))
 for j in iter(queue.get,None):
  i,seed,order=pl['groups'][j]
  path=P(pl['input'],i+'.txt')
  target=d/f'{j:05d}.json.gz'
  part=d/f'{j:05d}.partial.gz'
  rows=[]
  if target.exists() or part.exists():
   old=json.load(gzip.open(target if target.exists()else part))
   rows=old['rows']
   assert (old['plan_sha'],old['binaries'],old['name'],old['seed'])==(base['plan_sha'],binaries,i,seed)
   assert [a['method']for a in rows]==order[:len(rows)]
   for a in rows:verify(meta[i],path.read_bytes(),a['events'],a['wall'])
  for m in order[len(rows):]:
   print('start',time.time(),label,cpu,j,i,m)
   try:
    ext=m in ('SUM','MLP') and meta[i]['k']>512
    v=run(path,meta[i],seed,m,pl,P('ext').absolute() if ext else root)
    if ext:v['extended_model_sha256']=digest(P('ext/modelwide').read_bytes())
    v['cpu']=cpu
    rows.append(v)
    save(part,dict(**base,name=i,seed=seed,rows=rows))
    print('done',time.time(),label,cpu,j,i,m,round(v['wall'],3),v['on_time'])
   except Exception:
    print('FAIL',label,cpu,j,i,m,traceback.format_exc())
    break
  if len(rows)!=len(order):continue
  if not target.exists():part.replace(target)
  print('complete',label,j)
if __name__=='__main__':
 lock=open('run.lock','a');fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
 assert os.sched_getaffinity(0)==set(range(32))
 binaries={p:digest((root/p).read_bytes())for p in ['geosearch','modelwide','wide','rw','historywide','impulse','temper']}
 print('warming',time.time())
 info=qwarm.check(P('inputs/H-102.txt'))
 print('warm',info)
 for label in ('common48',):
  d,pl,meta=getplan(label)
  queue=ctx.SimpleQueue()
  jobs=[j for j in range(len(pl['groups']))if not (d/f'{j:05d}.json.gz').exists()]
  if not jobs:continue
  print('stage',label,len(jobs),time.time())
  ps=[ctx.Process(target=worker,args=(cpu,queue,label))for cpu in range(32)]
  for p in ps:p.start()
  for j in jobs:queue.put(j)
  for p in ps:queue.put(None)
  for p in ps:p.join()
  assert all(p.exitcode==0 for p in ps)
  assert all((d/f'{j:05d}.json.gz').exists()for j in jobs)
  print('finished',label,time.time())
