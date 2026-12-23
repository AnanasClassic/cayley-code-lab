"""Проверки на изменённых копиях. На диск не пишем изменённые входы. Python >=3.10, без -O."""
from pathlib import Path
from copy import deepcopy
from collections import Counter
from hashlib import sha256
import verify_controls as ctl, verify_originals as orig
import json, csv, zipfile
BASE=Path(__file__).resolve().parents[1]

def check():
 if not __debug__:raise SystemExit('Нельзя отключать assert')
 counts=Counter(); pos=Counter()
 def deny(name,which,*args):
  try:which(*args)
  except AssertionError:counts[name]+=1;return
  raise AssertionError('принята подмена '+name)
 def reject_old(kind,item,data):deny('original/'+kind,orig.verify,item,data)
 with zipfile.ZipFile(BASE/'data/original_exact.zip')as z:
  rows=json.loads(z.read('certificates.json'));modes=set()
  for r in rows:
   data=z.read('H/'+r['id']+'.txt');s=r['proof'];typ=s['type']; orig.verify(r,data);pos['original']+=1
   reject_old('distance_changed',dict(r,d=r['d']+1),data)
   # Удаляем символ из носителя. Само утверждение о длине тоже меняем.
   reject_old('missing_coordinate_and_adjusted_weight',dict(r,support=r['support'][1:],d=r['d']-1),data)
   # Меняем ровно одно значение в проверке на носителе слова, с обновлением внешнего хеша и без.
   c=r['support'][0]-1;bad=data[:c]+bytes([data[c]^1])+data[c+1:]
   reject_old('bit_changed',r,bad);reject_old('bit_and_hash_changed',dict(r,input_sha256=sha256(bad).hexdigest()),bad)
   if typ not in modes and typ not in ('columns','packing2'):
    u=deepcopy(r);b=u['proof']
    if typ=='cyclic':b['width']-=1
    elif typ=='shortened_BCH':b['modulus']=1<<b['m']
    elif typ=='product':b['X']=[a&~1 for a in b['X']]
    elif typ=='punctured_RM':b['r']-=1
    else:raise ValueError(typ)
    reject_old('defective_premise_'+typ,u,data);modes.add(typ)
  assert len(modes)==4 and pos['original']==56
 with zipfile.ZipFile(BASE/'data/controls_275.zip')as z:
  tables={};modes=set()
  for r in ctl.read('controls.csv'):
   a=z.read(r['archive_member']);n,k,d=map(int,(r['n'],r['k'],r['d']));x=(n+7)//8
   bad=bytes([a[0]^1])+a[1:];deny('controls/bit_changed',ctl.verify,r,bad,tables)
   if d in modes:continue
   ctl.verify(r,a,tables);modes.add(d);pos['controls_one_per_d']+=1
   def attempt(label,b):
    s=dict(r,sha256=sha256(b).hexdigest(),ones=sum(x.bit_count()for x in b));deny('controls/'+label,ctl.verify,s,b,tables)
   attempt('bit_hash_and_count_changed',bad)
   attempt('duplicated_row_with_updated_summary',a[x:2*x]+a[x:])
   # Живое полевое условие. Меняем функцию от координат: примитивность исчезает.
   deny('controls/field',ctl.verify,dict(r,polynomial_hex=hex(1<<int(r['field_m']))),a,tables)
   deny('controls/witness_half',ctl.verify,dict(r,d=str(d//2)),a,tables)
  assert len(modes)==5 and counts['controls/bit_changed']==275
 out=dict(reference_accepts=pos,mutated_rejects=counts,total_rejected=sum(counts.values()),scope='in-memory calls to verify(); not a formal proof or a chain-of-custody test')
 print(out);return out
if __name__=='__main__':
 (BASE/'verification'/'negative.json').write_text(json.dumps(check(),sort_keys=True,indent=2)+'\n')
