"""Distinct parameter sets of catalogued binary codes; no matrices are generated.
Requires Python 3.10+ and numpy. Run with the sibling project data folder present.
"""
from pathlib import Path
import numpy as np
import itertools, time, collections, csv, hashlib, zipfile, json, math, sys
ROOT=Path(__file__).resolve().parent
P=ROOT.parent/'research_proven_distances'/'data'
O=ROOT/'tables';O.mkdir(exist_ok=True)
start=time.monotonic()
def log(*msg):print(f'{time.monotonic()-start:6.1f}s',*msg,flush=True)
def rows(name):
 with (P/name).open(encoding='utf-8-sig') as f: return list(csv.DictReader(f))
def write(name,items):
 items=list(items)
 with (O/name).open('w',encoding='utf-8-sig',newline='') as f:
  w=csv.DictWriter(f,fieldnames=items[0]);w.writeheader();w.writerows(items)
def tr(r):return tuple(int(r[q]) for q in ('n','k','d'))
def digest(f):return hashlib.sha256(f.read_bytes()).hexdigest()
files=['strict_database.csv','strict_examples.csv','controls.csv','controls_275.zip']
manifest={f:digest(P/f) for f in files}
strict=rows(files[0]);source=[tr(r) for r in rows(files[1])]; ctrl=rows(files[2]); ready=[tr(r) for r in ctrl]
assert len(source)==21697==len(set(source)) and set(source)=={tr(r) for r in strict if int(r['verified'])}
assert sum(int(r['verified']) for r in strict)==1743274
assert all(1<=k<n and 2<=d<=n-k+1 and n<=261 for n,k,d in source)
assert len(ready)==len(set(ready))==275
with zipfile.ZipFile(P/files[3]) as z:
 assert len(z.namelist())==275 and all(hashlib.sha256(z.read(r['archive_member'])).hexdigest()==r['sha256'] for r in ctrl)
# Project's sufficient BCH rule, only used for the common window, not the whole BCH family.
def bch(n,k):
 m=(n-1).bit_length()
 return max((1<<s for s in range(2,m) if n-1-m*((1<<(s-1))-1)>=k),default=0)
assert all(bch(n,k)==d for n,k,d in ready)
window_bch=[(n,k,bch(n,k)) for n in range(128,513) for k in range((n+3)//4,3*n//4+1)]; assert min(d for _,_,d in window_bch)>=4
# k and d fit in 17 bits since n <= 261**2. The bottom bit marks a derivation free of repetition components.
M=1<<17;assert 261**2<M
S=collections.defaultdict(list)
for n,k,d in sorted(source):S[n].append((k,d))
A={l:np.asarray(p,dtype=np.int64).T.copy() for l,p in S.items()}
ns=sorted(A);counts=collections.Counter();ops=['tensor','sum','plotkin']
for op in ops:
 counts[op]=sum((len(S[a])*len(S[b]) if a!=b or op=='plotkin' else len(S[a])*(len(S[a])+1)//2) for a,b in (itertools.combinations_with_replacement(ns,2) if op!='plotkin' else zip(ns,ns)))
log('raw pairs',counts)
def unpack_plain(data):
 for n,vals in itertools.groupby(sorted(data),key=lambda t:t[0]):
  a=np.array(list(vals),dtype=np.int64);yield n,a[:,1],a[:,2],a[:,1]>1

def constructed(op):
 pairs=collections.defaultdict(list)
 for a,b in (itertools.combinations_with_replacement(ns,2) if op!='plotkin' else zip(ns,ns)):
  pairs[a*b if op=='tensor' else a+b].append((a,b))
 tot=0
 for n in sorted(pairs):
  if op=='tensor': parts=[]
  else: grid=np.zeros((n+1,n+1),np.uint8)
  for a,b in pairs[n]:
   x,y=A[a];u,v=A[b];x=x[:,None];y=y[:,None];good=(x>1)&(u>1)
   if op=='tensor':
    zz=((x*u)*M+y*v)*2+good
    if a==b: zz=zz[np.triu_indices(len(x))]
    else:zz=zz.ravel()
    tot+=zz.size;parts.append(zz)
   else:
    k=x+u;d=np.minimum(y*(2 if op=='plotkin' else 1),v)
    if op=='sum' and a==b:
     q=np.triu_indices(len(x));k,d,good=k[q],d[q],good[q]
    tot+=k.size
    # Multiple derivations can have one output; store the strongest flag.
    np.maximum.at(grid,(k,d),good.astype(np.uint8)+1)
  if op=='tensor':
   zz=np.concatenate(parts) if len(parts)>1 else parts[0];zz.sort();t=zz>>1
   last=np.empty(len(t),bool);last[:-1]=t[1:]!=t[:-1];last[-1]=True
   enc=t[last];k=enc>>17;d=enc&(M-1);good=(zz[last]&1).astype(bool)
  else:
   k,d=np.nonzero(grid);good=grid[k,d]==2
  yield n,k,d,good
 assert tot==counts[op]
# In this window the three constructions all have finite, comparable ranges of n and R.
# Full and subset statistics both weight a distinct (n,k,d) once in a method.
quant=['min','p10','p50','p90','max']; results=[]; lengths=[]; overlaps={}; cubes=[]; dists=[]; check={};summaries=[]

def stats(method,scope,pack):
 # pack has unique, lexicographically sorted rows. Work in chunks to limit memory use.
 L=len(pack); assert L>0
 idx=[0,(L-1)//10,(L-1)//2,(9*L-1)//10,L-1]
 hs={key:np.zeros(68122,dtype=np.int64) for key in ['n','k','r','d']}
 # chunks never split an n value
 bounds=np.r_[0,np.flatnonzero((pack[1:]>>34)!=(pack[:-1]>>34))+1,L];prev=0;nd=[];nk=0
 # Cross-tabulation of (n,d), counts are distinct n,d pairs and n,k,d triples separately.
 bins=collections.defaultdict(lambda:[0,0]); delta10=0
 for end in bounds[1:]:
  if end-prev<2000000 and end!=L:continue
  pp=pack[prev:end];prev=end;n=pp>>34;k=(pp>>17)&(M-1);d=pp&(M-1)
  assert (k>0).all() and (k<n).all() and (d>=2).all() and (d<=n-k+1).all()
  for key,arr in zip(hs,[n,k,n-k,d]):hs[key]+=np.bincount(arr,minlength=68122)
  delta10+=int(np.sum(10*d<n))
  nk+=1+int(np.sum((pp[1:]>>17)!=(pp[:-1]>>17)))
  pair=(n<<17)+d;pair.sort();keep=np.r_[0,np.flatnonzero(pair[1:]!=pair[:-1])+1,len(pair)];cnt=np.diff(keep);pair=pair[keep[:-1]];nd.append(pair)
  g=(np.frexp(pair>>17)[1]*32+np.frexp(pair&(M-1))[1]).astype(np.int32)
  b=np.bincount(g);c=np.bincount(g,weights=cnt)
  for i in np.flatnonzero(b):bins[int(i)][0]+=int(b[i]);bins[int(i)][1]+=int(c[i])
 nd=np.concatenate(nd)
 if method in ops and scope in ['all','window','no_rep']:overlaps[(scope,method)]=nd
 if scope=='window' and method=='bch_rule':overlaps[(scope,method)]=nd
 for j,(z,t) in sorted(bins.items()):cubes.append(dict(method=method,scope=scope,n_low=1<<(j//32-1),n_high=(1<<(j//32))-1,d_low=1<<(j%32-1),d_high=(1<<(j%32))-1,unique_nd=z,unique_nkd=t))
 assert sum(v[0] for v in bins.values())==len(nd) and sum(v[1] for v in bins.values())==L
 record=dict(method=method,scope=scope,nkd=L,nk=nk,nd=len(nd),n=np.count_nonzero(hs['n']).item() if hasattr(np.count_nonzero(hs['n']),'item') else int(np.count_nonzero(hs['n'])),k=int(np.count_nonzero(hs['k'])),r=int(np.count_nonzero(hs['r'])),d=int(np.count_nonzero(hs['d'])),delta_lt_10pct=delta10)
 summaries.append(record)
 for key,h in hs.items():
  vals=[int(x) for x in np.searchsorted(np.cumsum(h),np.array(idx)+1)]
  results.append(dict(method=method,scope=scope,feature=key,**dict(zip(quant,vals))))
  if key=='d':
   for e in np.flatnonzero(h):dists.append(dict(method=method,scope=scope,d=int(e),triples=int(h[e])))
 # Direct order statistics on actual ratios (no bin interpolation).
 for key in ('R','delta'):
  frac=np.empty(L,dtype=np.float64)
  for lo in range(0,L,2000000):
   seg=pack[lo:lo+2000000];v=(seg>>17)&(M-1) if key=='R' else (seg&(M-1));frac[lo:lo+len(seg)]=v/(seg>>34)
  frac.partition(sorted(set(idx)));vals=[float(x) for x in frac[idx]];del frac
  results.append(dict(method=method,scope=scope,feature=key,**dict(zip(quant,vals))))
 # Number of d values for each n; independent of number of k choices.
 ds=nd&(M-1);bylength=np.bincount(nd>>17,minlength=68122);ends=bylength.cumsum();nsup=np.flatnonzero(bylength)
 for n in nsup:
  i=ends[n]-bylength[n];lengths.append(dict(method=method,scope=scope,n=int(n),triples=int(hs['n'][n]),n_d=int(bylength[n]),d_min=int(ds[i]),d_med=int(ds[i+(bylength[n]-1)//2]),d_max=int(ds[ends[n]-1])))
 log(record)

def run(method,stream):
 packs=[];preset=[];win=[];sample={};total=0
 for n,k,d,good in stream:
  pp=((np.int64(n)*M+k)*M+d);total+=len(pp)
  if method!='bch_rule':packs.append(pp)
  if method not in ('bch_rule','bch_ready'):preset.append(np.packbits(good,bitorder='little'))
  if 128<=n<=512 and method!='bch_ready':win.append(pp[(4*k>=n)&(4*k<=3*n)])
  if method in ops and n in (12,64,127,195,256,320,512,522,1024,4080,68121):
   sample[int(n)]=[len(pp),int(np.sum(good)),hashlib.sha256(pp.astype('<i8').tobytes()).hexdigest(),hashlib.sha256(pp[good].astype('<i8').tobytes()).hexdigest()]
 if sample:check[method]=sample
 if win:stats(method,'window',np.concatenate(win))
 if packs:
  whole=np.concatenate(packs);stats(method,'all',whole)
  if preset:
   short=np.concatenate([p[np.unpackbits(g,bitorder='little',count=len(p)).astype(bool)] for p,g in zip(packs,preset)]);del whole,packs,preset
   stats(method,'no_rep',short)
 log(method,'finished',total)
for name,t in [('source',source),('bch_ready',ready),('bch_rule',window_bch)]:run(name,unpack_plain(t))
for op in ('plotkin','sum','tensor'):run(op,constructed(op))
# Spatial support intersections. Mask identifies methods having at least one k for a given n,d.
combo=[]
for scope in ('all','window','no_rep'):
 labels=ops+(['bch_rule'] if scope=='window' else [])
 union=np.unique(np.concatenate([overlaps[(scope,m)] for m in labels]));flag=np.zeros(len(union),np.uint8)
 for i,m in enumerate(labels):flag[np.searchsorted(union,overlaps[(scope,m)])]|=1<<i
 assert (flag!=0).all()
 for bit in range(1,1<<len(labels)):combo.append(dict(scope=scope,**{m:int(bool(bit&(1<<i))) if m in labels else '' for i,m in enumerate(ops+['bch_rule'])},nd=int(np.sum(flag==bit))))
for f,data in [('summary',summaries),('quantiles',results),('by_length',lengths),('by_distance',dists),('nd_bins',cubes),('nd_intersections',combo)]:write(f+'.csv',data)
(O/'audit.json').write_text(json.dumps(dict(inputs=manifest,source_records=1743274,parameter_pair_counts=counts,sample=check),indent=2)+'\n')
log('OK')
