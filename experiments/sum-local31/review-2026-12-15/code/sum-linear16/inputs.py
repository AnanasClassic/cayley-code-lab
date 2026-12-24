"""Generate benchmark inputs independently of solvers. Row strings use column 1 at left."""
from pathlib import Path
import random,hashlib,json,sys,math,concurrent.futures as cf
def digest(b):return hashlib.sha256(b).hexdigest()
lengths=[600,1200,2400,4800]
rates=[(1,3),(2,5),(3,5),(2,3)]
def specs(panel):
 if panel not in ['main','transfer']:raise ValueError(panel)
 for n in lengths:
  if panel=='main':
   for a,b in rates:
    for j in range(8):yield 'dense',n,n*a//b,j
  else:
   for a,b in rates:yield 'long',n,n*a//b,0
   for family,rs in [('regular',[(2,5),(2,3)]),('qc',[(1,3),(3,5)])]:
    for a,b in rs:
     for j in range(4):yield family,n,n*a//b,j
   if n in [1200,2400]:
    for off in (-1,0,1):
     for j in range(4):yield 'near',n,n//2+off,j
def fullrank(rows):
 piv={}
 for v in rows:
  while v and (m:=v.bit_length()) in piv:v^=piv[m]
  if not v:return False
  piv[v.bit_length()]=v
 return True
def regular(rng,n,r):
 d=3*n//r;assert d*r==3*n
 a=list(range(r))*d;rng.shuffle(a)
 for i in range(0,len(a),3):
  for j in (i+1,i+2):
   if a[j] in a[i:j]:
    for _ in range(100):
     u=rng.randrange(3*n);v=u-u%3
     if a[u] not in a[i:i+3] and a[j] not in a[v:v+3]:
      a[j],a[u]=a[u],a[j];break
 rows=[0]*r;seen=set()
 for j in range(n):
  t=tuple(sorted(a[3*j:3*j+3]))
  if len(set(t))!=3 or t in seen:return []
  seen.add(t)
  for v in t:rows[v]|=1<<j
 assert all(v.bit_count()==d for v in rows)
 return rows
def qc(rng,n,k):
 # [Q | I], Q composed of independent random binary circulant blocks
 m=math.gcd(n,k); mask=(1<<m)-1;rows=[]
 for y in range((n-k)//m):
  blocks=[rng.getrandbits(m)for _ in range(k//m)]
  for i in range(m):
   a=sum((((u<<i)|(u>>(m-i)))&mask)<<(j*m)for j,u in enumerate(blocks))
   rows.append(a|(1<<(k+len(rows))))
 return rows
def generate(t):
 f,n,k,j=t;name=f'{f}-{n}-{k}-{j:02d}'
 seed=int(digest(('binary-weights-paired-v1-1512/'+name).encode())[:16],16)
 g=random.Random(seed)
 for attempt in range(200):
  if f=='qc':rows=qc(g,n,k)
  elif f=='regular':rows=regular(g,n,n-k)
  else:rows=[g.getrandbits(n)for _ in range(n-k)]
  if rows and (f=='qc' or fullrank(rows)):break
 else:raise ValueError(name)
 raw=''.join(format(v,'0%db'%n)+'\n'for v in rows).encode()
 return dict(id=name,family=f,n=n,k=k,rng=seed,attempt=attempt,sha=digest(raw)),raw
def write(t):
 h,b=generate(t); p=Path('H',h['id']+'.txt')
 if p.exists():assert digest(p.read_bytes())==h['sha']
 else:p.write_bytes(b)
 return h
def plan(panel,entries):
 return dict(panel=panel,inputs=entries,short_seconds=8,long_seconds=60,
  seeds=[90261317,90261343],methods=['SUM','pilot','model'],extra='local31 on dense, near and long n<=4096')
if __name__=='__main__':
 panel=sys.argv[1]
 Path('H').mkdir(exist_ok=True)
 with cf.ProcessPoolExecutor(max_workers=12) as pool:
  entries=list(pool.map(write,specs(panel)))
 assert len({h['sha'] for h in entries})==len(entries)
 b=json.dumps(plan(panel,entries),sort_keys=True,indent=1).encode()
 dest=Path('manifest.json')
 if dest.exists():assert dest.read_bytes()==b
 else:dest.write_bytes(b)
 print(panel,len(entries),digest(b),flush=True)
