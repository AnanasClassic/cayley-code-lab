from qpanel import *
from collections import Counter
for label in ['web171','scale360']:
 d,plan,h=getplan(label)
 methods=Counter();totals=Counter();hits=Counter();cpu=set();length=0;groups=0;ev=0
 for j,(i,seed,order)in enumerate(plan['groups']):
  totals.update(order)
  p=d/f'{j:05d}.json.gz'
  if not p.is_file():p=d/f'{j:05d}.partial.gz'
  if not p.is_file():continue
  try:x=json.load(gzip.open(p))
  except FileNotFoundError:x=json.load(gzip.open(d/f'{j:05d}.json.gz'))
  rows=x['rows']; assert (x['name'],x['seed'],x['plan_sha'])==(i,seed,digest((d/'plan.json').read_bytes()))
  assert order[:len(rows)]==[a['method'] for a in rows]
  data=P(plan['input'],i+'.txt').read_bytes()
  for a in rows:
   verify(h[i],data,a['events'],a['wall'])
   assert a['on_time']==sum(z[0]<=plan['seconds']for z in a['events'])
   ev+=len(a['events']);methods[a['method']]+=1;cpu.add(a['cpu']);length+=a['wall']
   if a['on_time']:hits[a['method']]+=1
  groups+=len(rows)==len(order)
 print(label,groups,'blocks',sum(methods.values()),'/',sum(totals.values()),'runs',ev,'checked words',len(cpu),'cpus',round(length/3600,2),'CPU slot hours')
 print('runs',dict(methods),'returned by deadline',dict(hits))
