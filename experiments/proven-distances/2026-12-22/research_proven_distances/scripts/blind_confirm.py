"""A second, distance-free audit of proper binary cyclic tensor exclusion.
Use reciprocal coset contributions to Gram rank (not hull DP), and nullspace / Gram of H.
The unit-root exponent, not distance, decides oddness. Main output contains all negative certificates.
"""
from confirm_tensor import *
import math

@lru_cache(None)
def possible(a):
 step=a&-a;m=a//step;left=set(range(1,m));blocks=[]
 while left:
  x=min(left);sx=set();v=x
  while v not in sx:sx.add(v);v=v*2%m
  both=sx.union({(-j)%m for j in sx});left.difference_update(both);blocks.append((len(sx),len(both)//len(sx)))
 assert step*(1+sum(e*t for e,t in blocks))==a
 # Packed polynomial in Z[X,Y]: support only, index = degree*(a+1)+rank. No carries on OR.
 width=a+1;sz=(a+1)**2;prod=1
 for e,f in blocks:
  opts={(step-i, max(0,step-i-i))for i in range(step+1)} if f==1 else {(2*step-i-j,2*max(0,step-i-j)) for i in range(step+1)for j in range(step+1)}
  old=prod;prod=0
  for d,r in opts:prod|=old<<(e*(width*d+r))
  assert prod.bit_length()<=sz
 res=[]
 for odd in (0,1):
  z=0
  for i in ([0] if odd else range(1,step+1)):z|=prod<<(width*(step-i)+max(0,step-2*i))
  res.append(z)
 return res

@lru_cache(None)
def signatures(a,k):
 p=possible(a);mask=(1<<(k+1))-1;sh=k*(a+1)
 return tuple((o,x)for o,z in enumerate(p)for x in range(k+1)if (z>>(sh+x))&1)

def cols(G,n):return [sum(1<<j for j,y in enumerate(G) if y&(1<<i))for i in range(n)]

def basis(H,n,k):
 # Systematic row reduction, left-to-right.  A fundamental graph component is a smallest coordinate summand.
 B=[r for r in H];p=0;inds=[]
 for j in range(n):
  e=1<<j
  for i in range(p,len(B)):
   if B[i]&e:break
  else:continue
  B[p],B[i]=B[i],B[p];v=B[p];inds.append(j)
  for i,x in enumerate(B):
   if i!=p and x&e:B[i]=x^v
  p+=1
 assert p==n-k;return B[:p]

def groups(H,n,k):
 B=basis(H,n,k);parent=list(range(n))
 def rep(j):
  while parent[j]!=j:parent[j]=parent[parent[j]];j=parent[j]
  return j
 for x in B:
  v=(x&-x).bit_length()-1
  while x:
   low=x&-x;a=rep(v);b=rep(low.bit_length()-1);parent[a]=b;x^=low
 return sorted(Counter(rep(i)for i in range(n)).values())

def check():
 T=read(D/'evidence_status.csv');P=read(A/'coverage_by_pair.csv');required=set()
 @lru_cache(None)
 def pairs(n,k):
  sel=[]
  # Match the inventory of proper components even when opposite component would be full.
  for a in range(2,math.isqrt(n)+1):
   if n%a:continue
   b=n//a
   for u in range(1,a+1):
    if k%u:continue
    v=k//u
    if v>b:continue
    if u<a:required.add((a,u))
    if v<b:required.add((b,v))
    if u==a or v==b:continue
    if signatures(a,u)and signatures(b,v):sel.append((a,u,b,v))
  return sel
 seen={};results=[];ct=Counter();tr=[];decomp=[]
 for j,t in enumerate(T,1):
  n,k=int(t['n']),int(t['k']);opts=pairs(n,k);how='no cyclic factors';h=sq=pr=odd='';last=[];p=t['sha256'];dec=''
  if opts or math.gcd(n,k)>1:
   if p not in seen:
    raw=rawinput(t);assert sha(raw)==p;Q=[int(s,2)for s in raw.splitlines()];m=rank(Q);assert n-m==k
    o=int(rank(Q+[(1<<n)-1])>m);assert o==int(t['contains_odd']);seen[p]=dict(H=Q,odd=o)
   z=seen[p];H=z['H'];odd=z['odd']
   if math.gcd(n,k)>1:
    if 'groups'not in z:z['groups']=groups(H,n,k)
    gg=z['groups'];dec=','.join(map(str,gg));g=math.gcd(n,k,*Counter(gg).values());decomp.append(dict(row=j,id=t['id'],n=n,k=k,components=dec,gcd_repeat=g))
  if opts:
   l=[(a,u,x,b,v,y)for a,u,b,v in opts for s,x in signatures(a,u)for w,y in signatures(b,v)if s*w==odd];how='parity'
   if l:
    mat=[int(''.join('1' if (x&b).bit_count()%2 else '0'for b in H),2)for x in H];h=n-k-rank(mat);s=set(entry for entry in l if entry[2]*entry[5]==k-h);how='Gram'
    if s and h==0:
     pr=proj_check(H,n);assert pr;how='projection'
    if s and h:
     K=radical(H,n);assert len(K)==h;sq=rank(x&y for x in K for y in K if x<=y);how='square'
     for a,u,x,b,v,y in s:
      if not x*y:i,f=u,v
      elif x==u:i,f=u,v-y
      elif y==v:i,f=u-x,v
      else:last.append((a,u,x,b,v,y));continue
      assert i*f==h;upper=lambda d,w:min(d,w*(w+1)//2)
      if any(sq%d==0 and i<=d<=upper(a,i) and f<=sq//d<=upper(b,f) for d in range(1,sq+1)):last.append((a,u,x,b,v,y))
     if last:
      assert all((a,u)==(3,2)or(b,v)==(3,2)for a,u,x,b,v,y in last)
      M=null_basis(H,n);C=cols(M,n);assert len(set(C))==n and 0 not in C;D0=set(C)
      # An [3,2] cyclic factor implies a zero-sum triple through every column.
      assert not any((c^C[0]) in D0 for c in C[1:]);how='no triple';tr.append(dict(row=j,id=t['id'],possibilities=sorted(last),columns=n,chosen_column=n,zero_sums_through_chosen=0))
  ct[how]+=1;results.append(dict(row=j,id=t['id'],n=n,k=k,options=len(opts),odd=odd,h=h,sq=sq,projection=pr,first=how))
  if j%100==0:print(j,ct,flush=True)
 orig=read(A/'blind_all_cyclic.csv');assert len(orig)==len(results)
 for x,y in zip(orig,results):
  assert x['id']==y['id'] and x['first']==('open' if y['first']=='no triple'else y['first']) and str(y['h'])==x['h'] and str(y['sq'])==x['square']
 shape=read(A/'factor_shapes.csv');assert {(int(x['n']),int(x['k']),int(x['gram']),int(x['odd']))for x in shape}=={(a,k,r,o)for a,k in required for o,r in signatures(a,k)}
 put(V/'cyclic_blind.csv',results);put(V/'cyclic_triple.csv',tr);put(A/'full_factor.csv',decomp)
 e=dict(rows=len(T),count=len({(r['n'],r['k'])for r in results if r['options']}),conditions=ct,rows_full_repeat=len(decomp),cannot_exclude_full=[r for r in decomp if r['gcd_repeat']>1]);dump(V/'cyclic_blind.json',e);print(e,flush=True)
if __name__=='__main__':check()
