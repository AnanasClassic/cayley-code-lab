"""Independent cross-check on (n,d) supports and full common-window profiles.
Groups first by n,d and uses a bit for each k instead of sorting triples.
Python standard library 3.10+ only.
"""
from pathlib import Path
import csv, collections, math, sys, hashlib, struct, itertools as it,json,time
ROOT=Path(__file__).resolve().parent;P=ROOT.parent/'research_proven_distances'/'data'; O=ROOT/'tables'
def read(path):
 with path.open(encoding='utf-8-sig') as f:return list(csv.DictReader(f))
audit=json.loads((O/'audit.json').read_text());source=sorted((int(r['n']),int(r['k']),int(r['d'])) for r in read(P/'strict_database.csv') if int(r['verified']))
counts={(r['method'],r['scope']):r for r in read(O/'summary.csv')};qt={(r['method'],r['scope'],r['feature']):r for r in read(O/'quantiles.csv')};perlen={(r['method'],r['scope'],int(r['n'])):tuple(map(int,[r[x] for x in ('triples','n_d','d_min','d_med','d_max')])) for r in read(O/'by_length.csv')}
methods=['tensor','sum','plotkin','bch_rule'];W=collections.defaultdict(dict);R=collections.defaultdict(list);B=collections.defaultdict(dict)
for n,k,d in source:
 R[n].append((k,d));B[n][d]=B[n].get(d,0)|(1<<k)
def bits(x):
 while x:
  low=x&-x;yield low.bit_length()-1;x-=low

def verify(m,scope,n,arr):
 vals=sorted(arr);L=len(vals);assert perlen[m,scope,n][1:]==(L,vals[0],vals[(L-1)//2],vals[-1]),(m,scope,n)

def check_overlaps(scope,support):
 target={tuple(i for i,op in enumerate(methods) if r[op]=='1'):int(r['nd']) for r in read(O/'nd_intersections.csv') if r['scope']==scope};c=collections.Counter(tuple(i for i in range(len(methods)) if b&(1<<i)) for b in support.values());assert all(c[x]==v for x,v in target.items()) and sum(target.values())==len(support)

def pair_check(scope):
 # A second projection over the much smaller (n,d) list, no k counts required.
 mask=collections.defaultdict(int); pairs=sorted({(n,d) for n,k,d in source if scope=='all' or k>1});base=collections.defaultdict(list)
 for n,d in pairs:base[n].append(d)
 for (n,d),(m,e) in it.combinations_with_replacement(pairs,2):
  mask[n*m,d*e]|=1;mask[n+m,min(d,e)]|=2
 for n,ds in base.items():
  for x,y in it.product(ds,repeat=2):mask[2*n,min(2*x,y)]|=4
 check_overlaps(scope,mask)
 for i,op in enumerate(methods[:3]):
  by=collections.defaultdict(list)
  for (n,d),v in mask.items():
   if v&(1<<i):by[n].append(d)
  assert len(by)==int(counts[op,scope]['n']) and sum(map(len,by.values()))==int(counts[op,scope]['nd'])
  for n,a in by.items():verify(op,scope,n,a)
 print('support',scope,len(mask),'OK',flush=True)
for key in ('all','no_rep'):pair_check(key)
# Check exact triples and both flags on selected full length layers by a Cartesian pass.
for op,sample in audit['sample'].items():
 for length,want in sample.items():
  n=int(length);out=set();nr=set()
  for a in R:
   if op=='tensor' and n%a:continue
   b=n//a if op=='tensor' else n-a
   if b not in R or (op=='plotkin' and a!=b):continue
   for (k,d),(j,e) in it.product(R[a],R[b]):
    z=(k*j,d*e) if op=='tensor' else (k+j,min(d*(1+(op=='plotkin')),e));out.add(z)
    if k>1 and j>1:nr.add(z)
  def hh(z):return hashlib.sha256(b''.join(struct.pack('<Q',(n<<34)+(k<<17)+d) for k,d in sorted(z))).hexdigest()
  assert [len(out),len(nr),hh(out),hh(nr)]==want,(op,n)
 print('checked slices',op,len(sample),flush=True)
# Window: Minkowski sum via shifts and product via enumeration on the k-support.
for a,b in it.combinations_with_replacement(sorted(B),2):
 if 128<=a*b<=512:
  p=W['tensor'].setdefault(a*b,{})
  for d,S in B[a].items():
   for e,T in B[b].items():
    q=p.get(d*e,0)
    for i in bits(S):
     for j in bits(T):q|=1<<(i*j)
    p[d*e]=q
 if 128<=a+b<=512:
  for op in (('sum','plotkin') if a==b else ('sum',)):
   p=W[op].setdefault(a+b,{})
   for d,S in B[a].items():
    for e,T in B[b].items():
     f=min(d*(2 if op=='plotkin' else 1),e);q=p.get(f,0)
     if S.bit_count()<T.bit_count():
      for j in bits(S):q|=T<<j
     else:
      for j in bits(T):q|=S<<j
     p[f]=q
for n in range(128,513):
 m=math.ceil(math.log2(n));p=W['bch_rule'].setdefault(n,{})
 for k in range(math.ceil(n/4),math.floor(n*3/4)+1):
  # Solve D/2 <= 1+floor((n-k-1)/m), round down to a power of two.
  d=1<<min(m-1,int(math.log2(2+2*((n-k-1)//m))));p[d]=p.get(d,0)|(1<<k)

def qcheck(op,key,values):
 q=qt[op,'window',key];t=sorted(values);L=len(t)
 for name,r in [('min',0),('p10',.1),('p50',.5),('p90',.9),('max',1)]:assert t[max(0,math.ceil(r*L)-1)]==float(q[name]),(op,name,key)
points=[];masks=collections.defaultdict(int); selection={}
for i,op in enumerate(methods):
 triples=[];f=counts[op,'window']
 for n,h in sorted(W[op].items()):
  mask=(1<<(3*n//4+1))-(1<<((n+3)//4));ds=[];num=0
  for d,t in sorted(h.items()):
   t&=mask
   if not t:continue
   masks[n,d]|=1<<i;ds.append(d);c=t.bit_count();num+=c;points.append([op,n,d,c]);triples.extend((n,k,d) for k in bits(t))
  if ds:
   verify(op,'window',n,ds);assert perlen[op,'window',n][0]==num
 assert len(triples)==int(f['nkd']);assert len({(n,k) for n,k,d in triples})==int(f['nk'])
 assert sum(10*d<n for n,k,d in triples)==int(f['delta_lt_10pct'])
 for q,t in zip(('n','k','d'),zip(*triples)):qcheck(op,q,t)
 qcheck(op,'r',(n-k for n,k,d in triples));qcheck(op,'R',(k/n for n,k,d in triples));qcheck(op,'delta',(d/n for n,k,d in triples))
 selection[op]=sorted({d for n,k,d in triples if n==256});print('window',op,len(triples),'OK; d at n=256:',selection[op],flush=True)
check_overlaps('window',masks)
with (O/'window_nd.csv').open('w',encoding='utf-8-sig',newline='') as f:
 w=csv.writer(f);w.writerow(['method','n','d','different_k']);w.writerows(points)
print('PASS: independent n,d supports, common window, overlaps, sample hashes.')
