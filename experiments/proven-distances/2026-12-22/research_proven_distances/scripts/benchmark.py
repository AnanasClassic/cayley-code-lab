"""Verify historical inputs and existing word witnesses against the actual parity checks, without a solver."""
from shared import *
from collections import defaultdict,Counter
import gzip,statistics,io,sys
from database import old
P=first('*14*/work/study');W=first('*16*Отч*/work/open');LONG=first('*16*Отч*/outputs/SUM-Linear-Sis*zip');FRAME=first('*16*Отч*/outputs/Linear-by*')
def unit(row):return row['panel'],row['id']
def spec():
 frame=read(FRAME);cm={r['id']:r for r in json.loads((P/'common48.json').read_text())};plans={x:json.loads((P/f'night15/{x}/plan.json').read_text())['H']for x in ['cyclic','replay','high','fresh','regular']};m=defaultdict(list)
 for r in json.loads((W/'all.json').read_text()):
  if r['group'].startswith('15dec/')or r['group']=='v1/common48':m[r['group'],r['id']].append(r)
 return frame,cm,plans,m

def area(r):
 # Transparent reconstruction of the published dense binary input, not a result run.
 n,k=int(r['n']),int(r['k']);seed=int(sha(('binary-weights-paired-v1-1512/'+r['id']).encode())[:16],16);rng=random.Random(seed)
 for attempt in range(200):
  a=[rng.getrandbits(n)for _ in range(n-k)];b={}
  for v in a:
   while v and (j:=v.bit_length())in b:v^=b[j]
   if v:b[v.bit_length()]=v
  if len(b)==n-k:break
 else:raise AssertionError
 return ''.join(f'{v:0{n}b}\n'for v in a).encode()

def rawinput(r):
 if r['panel']=='area26':return area(r)
 p=P/'inputs' if r['panel']=='v1/common48' else P/'night15'/r['panel'].split('/')[1];return (p/(r['id']+'.txt')).read_bytes()

def inverse(p):
 y=[0]*len(p)
 for i,j in enumerate(p):y[j]=i
 return y
def apply(x,pi):return sum(1<<j for i,j in enumerate(pi)if x>>i&1)
def scramble_pi(N,H,rng):
 # Recreate only the coordinate relabelling; no guest code executed.
 a=list(range(len(H)));rng.shuffle(a)
 for _ in range(len(H)*16):rng.sample(range(len(H)),2)
 pi=list(range(N));rng.shuffle(pi);return pi

def product(t,H,n,k):
 r=random.Random(t['seed']);i=t['rep'];r.randrange(311,494) if i%2==0 else r.randrange(420,589)
 a=r.randrange(17,25);b=r.randrange(19,27);ka=min(16,a-r.randrange(6,10));kb=min(16,b-r.randrange(7,11));assert a*b==n and k==ka*kb
 def component(a,h):
  for _ in range(500):
   X=[r.getrandbits(a)for i in range(a-h)]
   if len(rref(X,a))!=a-h:continue
   C=colvec(X,a)
   if 0 not in C and len(set(C))==a:return X
  raise AssertionError
 X=component(a,ka);Y=component(b,kb);pi=scramble_pi(n,H,r);Z=[x<<(i*b)for i in range(a)for x in Y]+[sum(1<<(i*b+j) for i in range(a)if x>>i&1)for j in range(b)for x in X]
 assert rref((apply(x,pi)for x in Z),n)==rref(H,n)
 return dict(type='product',a=a,b=b,ka=ka,kb=kb,X=X,Y=Y,pi=pi),9

def shorten(t,H,n,k):
 rng=random.Random(t['seed']);i=t['rep'];nn=rng.randrange(311,494)if i%2==0 else rng.randrange(420,589);assert n==nn
 m=9 if n<=511 else 10;N=(1<<m)-1
 if t['family']=='RM-punctured':
  degree=3 if m==9 and n<354 else 4;cols=rng.sample(range(N+1),n);G=[sum(1<<j for j,x in enumerate(cols)if x&b==b)for b in range(N+1) if b.bit_count()<=degree];assert len(rref(G,n))==k and all(orth(v,H)for v in G)
  return dict(type='punctured_RM',m=m,r=degree,kept=cols),max(1,2**(m-degree)-(N+1-n))
 T=max(2,round((n-round(n*[.43,.56,.63,.36,.53,.45][i%6]))/m));F={9:0x211,10:0x409}[m];powers=[];x=1
 for _ in range(N):
  powers.append(x);x<<=1
  if x>>m:x^=F
 assert x==1 and len(set(powers))==N and 0 not in powers
 cols=rng.sample(range(N),n);checks=[sum(((powers[(a*j)%N]>>u)&1)<<z for z,j in enumerate(cols))for a in range(1,2*T+1,2)for u in range(m)];assert rref(checks,n)==rref(H,n)
 return dict(type='shortened_BCH',m=m,modulus=F,t=T,kept=cols),2*T+1

def prepold():return {f'dup{i}':(i,n,k,d,g,Dv)for i,n,k,d,g,Dv in old()}
def verify_dup(code,key,meta,H,n,k,ref):
 idx,N,K,d,g,Dv=ref[code];assert (n,k)==(N,K)
 pi=inverse(meta['perm']);assert sorted(pi)==list(range(n));assert meta['target']==d and int(meta['octal'],8)==g
 G=[apply(g<<i,pi)for i in range(k)];assert all(orth(x,H)for x in G),(key,'coordinate map');return d,Dv,idx

def verify_run(ev,H,n,sec):
 last=0;best=n+1
 for ts,w,S in ev:
  assert 0<=last<=ts<=sec and w==len(S)<best and S==sorted(set(S));assert orth(vec(S,n),H);last=ts;best=w
 assert best<=n

def do():
 frame,cm,plans,runs=spec();ref=prepold();z=zipfile.ZipFile(LONG);evarea=defaultdict(list);logs=Counter();audit=[];special={};observations=[];memo={};pairs={};parents={};bounds=[];groupclasses={};rinfo={};events=0;starts=0;usages=0
 for f in z.namelist():
  if ('/bench/'in f or '/common/'in f)and f.endswith('_Linear.json.gz'):
   w=json.loads(gzip.decompress(z.read(f)));evarea[w['id']].append((w,f))
 for rid,r in enumerate(frame,1):
  name=r['id'];panel=r['panel'];n,k,sec=int(r['n']),int(r['k']),int(r['seconds']);key=unit(r);tag=panel.split('/')[-1];family=r['family'];extra={};source='';d=div=row='';parent=name;cls=family;refkind='';Gid='';sv='';pi=None
  if tag in plans:
   meta=plans[tag][name];assert (n,k)==(meta['n'],meta['k']);parent=meta.get('code',name)
   if tag in ['cyclic','high']:cls='cyclic';pi=inverse(meta['perm']);sv=meta['tag']
   elif tag=='replay':cls=cm[parent]['family'];pi=inverse(meta['perm'])
   elif tag=='fresh':cls='QC ('+name.split('-')[0]+')'
  if key not in memo:
   raw=rawinput(r);H=matrix(raw,n);shaH=sha(raw);B=rref(H,n);assert len(B)==n-k,(name,n,k,len(B));sig=chkhash(B,n);density=sum(h.bit_count()for h in H)/(len(H)*n)
   if r['density']:assert abs(density-float(r['density']))<1e-8,(name,density,r['density'])
   if tag in plans:assert meta['sha256']==shaH
   if tag=='common48':assert cm[name]['sha256']==shaH
   if tag in ['cyclic','high']:
    d,div,row=verify_dup(parent,name,meta,H,n,k,ref);source='D102';refkind='B1';extra=dict(type='cyclic',row=row,perm=pi)
   if tag=='replay':
    orig=matrix((P/'inputs'/(parent+'.txt')).read_bytes(),n);assert sorted(pi)==list(range(n)) and rref((apply(h,pi)for h in orig),n)==B;extra=dict(type='replay',original=parent,perm=pi)
   # full rank plus row equality is checked on area; strictly no assumption on distance from pseudorandomness
   if tag=='area26':low,how=1,'universal'
   else:low,how=basic_lower(H,n)
   if family=='product':extra,low=product(cm[name],H,n,k);how='product_columns'
   if family in ('BCH-short','RM-punctured'):
    extra,l=shorten(cm[name],H,n,k)
    if l>low:low,how=l,extra['type']
   if extra:special[name]=extra
   E=[]
   if tag=='area26':
    for w,f in evarea[name]:
     assert w['sha']==shaH and w['method']=='Linear';E.append((w['events'],600,w['seed'],f))
   else:
    for t in runs[key]:
     path=W/'R'/('%04d.json.gz'%t['num']);w=json.load(gzip.open(path));assert w['row']==t and t['sha256']==shaH and w['weight']==w['events'][-1][1];E.append((w['events'],sec,t['seed'],path.name))
   for e,time,seed,f in E:
    verify_run(e,H,n,time);events+=len(e);starts+=1
   memo[key]=shaH,sig,len(H),density,low,how,E
  shaH,sig,m,density,L,how,E=memo[key];assert len(E)==int(r['starts']) and len(set(e[2]for e in E))==len(E)
  vals=[]
  for ev,_,seed,f in E:
   t,w,S=next(t for t in reversed(ev) if t[0]<=sec);vals.append((w,S));usages+=1
   observations.append(dict(row=rid,panel=panel,id=name,seconds=sec,seed=seed,at_time=t,weight=w,support=' '.join(map(str,S)),input_sha256=shaH,log=f))
  assert math.isclose(sum(w for w,x in vals)/len(vals),float(r['Linear']),abs_tol=1e-8),(name,r['Linear'],vals,sec)
  U,S=min(vals);assert L<=U and (not d or L<=d<=U),(name,L,d,U)
  if L==U:refkind='A2';source='local:'+how;d=U
  if not d:refkind='C1' if L>1 else 'C3'
  if parent in groupclasses:assert groupclasses[parent]==cls
  groupclasses[parent]=cls
  audit.append(dict(row=rid,panel=panel,id=name,seconds=sec,n=n,k=k,r=n-k,R=k/n,family=family,lineage=cls,parent=parent,rows_H=m,density=density,input_sha256=shaH,space_hash=sig,source=source,source_row=row,selection=sv,source_divisor=div,grade=refkind,d_label=d,delta=d/n if d else '',L=L,U=U,lower_reason=how,starts=len(E),equal_label_runs=sum(w==d for w,x in vals) if d else '',equal_label_at_least_once=int(U==d)if d else ''))
  if rid%100==0:print(rid,events,flush=True)
 put(D/'benchmark.csv',audit);put(D/'upper_witnesses.csv',observations);dump(D/'structural_certificates.json',special)
 rep=dict(rows=len(audit),events=events,runs=starts,run_cutoffs=usages,verified_linear_means=len(audit),ids=len(memo),spaces=len(set(x['space_hash']for x in audit)),parents=len(set(x['parent']for x in audit)),labels=dict(Counter(x['grade']for x in audit)),lineages=dict(Counter(x['lineage'] for x in audit)),proofs=dict(Counter(x['lower_reason']for x in audit if x['grade']=='A2')));dump(V/'benchmark_audit.json',rep);print({k:v for k,v in rep.items() if k!='lineages'});print([(r['id'],r['d_label'],r['lower_reason'])for r in audit if r['grade']=='A2'])
if __name__=='__main__':do()
