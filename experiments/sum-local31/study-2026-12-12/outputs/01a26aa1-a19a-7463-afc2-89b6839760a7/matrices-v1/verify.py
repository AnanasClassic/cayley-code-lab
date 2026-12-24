from pathlib import Path as P
import json,random,collections,csv,io,zipfile,glob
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
  if all(x.bit_count()==d for x in rows)and len(set(tuple(sorted(a[i:i+3])) for i in range(0,len(a),3)))==n:return rows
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
import hashlib
def sha(b):return hashlib.sha256(b).hexdigest()
base=P(__file__).resolve().parent
assert sha((base/'manifest.csv').read_bytes())=='ffbf9a6f39f7bacd9f98907d0fb23ae76cf70f13ae3a15ff42403712891dfe9e'
rows=list(csv.DictReader((base/'manifest.csv').open()))
assert len(rows)==len({r['rref_sha256']for r in rows})==819
cells=collections.Counter()
with zipfile.ZipFile(base/'open.zip')as z:
 assert len(z.namelist())==723
 for r in rows:
  if r['panel']=='SEALED':continue
  raw=z.read(r['panel']+'/'+r['id']+'.txt')
  assert sha(raw)==r['sha256']
  n,k=int(r['n']),int(r['k'])
  a=raw.splitlines()
  assert all(len(x)==n and set(x)<=set(b'01')for x in a)
  piv={}
  for s in a:
   x=int(s[::-1],2)
   while x and x.bit_length()in piv:x^=piv[x.bit_length()]
   if x:piv[x.bit_length()]=x
  assert len(piv)==n-k
  if r['panel']=='SCALE360':
   assert generate(n,k,r['family'],int(r['seed']))==(raw,int(r['rank_retries']))
   cells[n,k,r['family']]+=1
   if r['family']=='regular':
    assert all(x.count(b'1')==3*n//(n-k)for x in a)
    cols=list(zip(*a));assert len(set(cols))==n and all(c.count(49)==3 for c in cols)
assert len(cells)==36 and set(cells.values())=={10}
print('OK: 723 open matrices, 360 regenerated, 36 cells, 819 distinct RREF digests')
