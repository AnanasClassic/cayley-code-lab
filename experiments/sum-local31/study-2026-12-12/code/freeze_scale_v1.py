from pathlib import Path as P
from prepare import canonical,digest
import json,random,collections,csv,io,zipfile,glob
out=P('../../outputs/01a26aa1-a19a-7463-afc2-89b6839760a7/matrices-v1')
out.mkdir(exist_ok=True)
def freeze(p,b):
 if p.exists():assert p.read_bytes()==b,p
 else:p.write_bytes(b)
def read(p):return json.loads(P(p).read_bytes())
def regular(n,m,rng):
 d=3*n//m
 for _ in range(100):
  a=list(range(m))*d;rng.shuffle(a)
  for i in range(0,len(a),3):
   for j in range(i+1,i+3):
    if a[j] in a[i:j]:
     for _ in range(100):
      u=rng.randrange(len(a));v=u-u%3
      if a[u] not in a[i:i+3] and a[j] not in a[v:v+3]:
       a[j],a[u]=a[u],a[j];break
  rows=[0]*m
  for j,v in enumerate(a):rows[v]|=1<<(j//3)
  if all(x.bit_count()==d for x in rows)and len(set(a[i:i+3] and tuple(sorted(a[i:i+3])) for i in range(0,len(a),3)))==n:return rows
 raise ValueError(n)
def generate(n,k,f,seed):
 m=n-k;rng=random.Random(seed)
 for trial in range(100):
  rows=[rng.getrandbits(n) for _ in range(m)] if f=='dense' else regular(n,m,rng)
  piv={}
  for x in rows:
   while x and x.bit_length()in piv:x^=piv[x.bit_length()]
   if not x:break
   piv[x.bit_length()]=x
  if len(piv)==m:return ''.join(f'{x:0{n}b}\n'for x in rows).encode(),trial
 raise ValueError((n,k,f,seed))
def build():
 for label in ['WEB171','SEALED','COMMON48']:
  for row in P('docs/'+label+'.sha256').read_text().splitlines():
   h,p=row.split(maxsplit=1)
   if p in ('sealed.json','common48.json','results/'+label.lower()+'/plan.json'):assert digest(P(p).read_bytes())==h
 old={r['rref_sha256']for f in glob.glob('*.json') for r in read(f) if 'rref_sha256'in r}
 rows=[];files={};seen=set()
 def add(group,i,f,raw,n,k,target='',status='none',seed='',trial='',check=None):
  nn,rank,h=canonical(raw);assert (nn,rank)==(n,n-k) and h not in seen and i not in files,i
  if check:assert check==h
  if group=='SCALE360':assert h not in old
  seen.add(h);files[i]=raw
  rows.append(dict(panel=group,id=i,family=f,n=n,k=k,ones=raw.count(b'1'),target=target,target_type=status,seed=seed,rank_retries=trial,sha256=digest(raw),rref_sha256=h))
 for r in read('ghcheck/benchmarks.json'):
  i=r['id'];raw=P('ghcheck/H',i+'.txt').read_bytes();assert digest(raw)==r['H_sha256']
  add('PAPER140'if r['group']in ('CodeTables','LDPC')else 'EXTRA31',i,r['group'],raw,r['n'],r['k'],r['reference'] or '','exact'if r['exact']else 'upper'if r['reference']else 'none')
 sealed=set()
 for label in ('common48','sealed'):
  for r in read(label+'.json'):
   i=r['id'];raw=P('inputs',i+'.txt').read_bytes();assert digest(raw)==r['sha256']
   add(label.upper(),i,r['family'],raw,r['n'],r['k'],seed=r['seed'],check=r['rref_sha256'])
   if label=='sealed':sealed.add((r['n'],r['k']))
 print('verified',len(rows),flush=True)
 for n in (96,144,216,324,488,732):
  for q in (1,2,3):
   k=n*q//4;assert (n,k)not in sealed
   for f in ('dense','regular'):
    for rep in range(10):
     i=f'scale1-{f}-{n}-{k}-{rep:02}'
     seed=int(digest(i.encode())[:12],16)
     raw,t=generate(n,k,f,seed)
     add('SCALE360',i,f,raw,n,k,seed=seed,trial=t)
  print(n,len(rows),flush=True)
 assert len(seen)==819
 s=io.StringIO();w=csv.DictWriter(s,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
 freeze(out/'manifest.csv',s.getvalue().encode())
 with zipfile.ZipFile(out/'open.zip','w')as z:
  for r in rows:
   if r['panel']=='SEALED':continue
   i=r['id'];z.writestr(zipfile.ZipInfo(r['panel']+'/'+i+'.txt'),files[i],compress_type=zipfile.ZIP_DEFLATED)
 print(digest(s.getvalue().encode()))
if __name__=='__main__':build()
