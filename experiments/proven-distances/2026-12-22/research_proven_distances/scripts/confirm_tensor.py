"""Independent pass: circulant autocorrelations for factors; Gram of redundant H for targets.
Never reads the first exclusion labels until every remaining candidate has been ruled out.
"""
from shared import *
from benchmark import rawinput
from collections import defaultdict, Counter
from functools import lru_cache
from verify_originals import rank

def prod(a,b):
 c=0
 while a:
  low=a&-a;c^=b<<(low.bit_length()-1);a-=low
 return c

def autocor(n,g):
 # n shifted generators, possibly redundant, give a circulant Gram matrix.
 h=int(bin(g)[2:][::-1],2);a=prod(g,h);b=(1<<n)+1
 while b:a,b=b,rem(a,b)
 return n+1-a.bit_length()

def check_factors():
 bits=(D/'strict_mask.bin').read_bytes();H=Counter();z=zipfile.ZipFile(CACHE/'15m/cyclicCodeDatabase-2026-12-20.zip')
 with z.open('cyclicCodeDatabase.txt')as fp:
  for i,s in enumerate(fp):
   if bits[i//8]&(1<<(i%8)):
    a,b=s.split(b'] poly=');n,k,d=map(int,a[1:].split(b','));g=int(b.split()[0],8);H[n,k,d,autocor(n,g),g.bit_count()&1]+=1
 h={tuple(int(a[k])for k in ('n','k','d','rank','odd')):int(a['rows'])for a in read(D/'factor_gram.csv')}
 assert h==H;return sum(h.values())

def null_basis(X,n):
 # Orthogonal complement with least-significant pivots and descending substitution.
 T={}
 for x in X:
  while x and x&-x in T:x^=T[x&-x]
  if x:T[x&-x]=x
 rows=[];items=sorted(T.items(),reverse=True)
 for i in range(n):
  if (1<<i)in T:continue
  q=1<<i
  for l,r in items:
   if (q&r).bit_count()%2:q^=l
  assert orth(q,X);rows.append(q)
 assert len(rows)+len(T)==n;return rows

def radical(H,n):
 # Compute the common nullspace by appending an independent basis of the kernel of H.
 return null_basis(H+null_basis(H,n),n)

def proj_check(H,n):
 # Solve B B^t x = B e_j on the check side. Each projected vector is unique in the LCD case.
 E={}
 for v in H:
  u=sum((1<<j)for j,b in enumerate(H)if(v&b).bit_count()%2)
  while u and u&-u in E:
   s,w=E[u&-u];u^=s;v^=w
  if u:E[u&-u]=u,v
  else:assert not v
 W=[]
 for i in range(n):
  u=sum(1<<j for j,b in enumerate(H)if(b>>i)&1);c=1<<i
  while u:
   s,w=E[u&-u];u^=s;c^=w
  assert orth(c,H);W.append((c.bit_count(),c>>i&1))
  if W[-1]!=W[0]:return (i,W[0],W[-1])
 return None

def check():
 T=defaultdict(list)
 for q in read(D/'factor_gram.csv'):T[int(q['n']),int(q['k'])].append(tuple(int(q[c])for c in ('d','rank','odd')))
 @lru_cache(None)
 def choices(n,k):
  R=[]
  for (a,u),F in T.items():
   if n%a or k%u:continue
   b=n//a;v=k//u
   for d,x,s in F:
    for e,y,t in T.get((b,v),[]):R.append((a,u,b,v,d*e,x,y,s*t))
  return R
 W=[];mem={}
 for q,t in zip(read(D/'evidence_status.csv'),read(D/'verified_intervals.csv')):
  assert q['id']==t['id'];n,k=int(q['n']),int(q['k']);opts=choices(n,k)
  if not opts:continue
  L,U,c=map(int,[t['proved_lower'],t['proved_upper'],q['weight_multiple']]);dd=[r for r in opts if L<=r[4]<=U and r[4]%c==0];condition='d';sq=proj='';h=''
  if dd:
   raw=rawinput(q);assert sha(raw)==q['sha256'];H=[int(v,2)for v in raw.splitlines()];m=rank(H);assert n-m==k;odd=rank(H+[(1<<n)-1])-m;assert odd==int(q['contains_odd']);sel=[r for r in dd if r[-1]==odd];condition='parity'
   if sel:
    if q['sha256']not in mem:
     mat=[int(''.join('1'if (x&b).bit_count()&1 else '0'for b in H),2)for x in H];mem[q['sha256']]=m-rank(mat)
    h=mem[q['sha256']];left=[r for r in sel if r[5]*r[6]==k-h];condition='Gram'
    if left:
     if h==0:
      proj=proj_check(H,n);assert proj;condition='nontransitive'
     else:
      K=radical(H,n);assert len(K)==h;sq=rank(x&y for x in K for y in K if x<=y);condition='square'
      for a,u,b,v,d,x,y,s in left:
       if x*y==0:U1,V1=u,v
       elif x==u:U1,V1=u,v-y
       elif y==v:U1,V1=u-x,v
       else:raise ValueError((u,v,x,y))
       lim1=min(a,U1*(U1+1)//2);lim2=min(b,V1*(V1+1)//2);assert not any(sq%i==0 and U1<=i<=lim1 and V1<=sq//i<=lim2 for i in range(1,sq+1))
  W.append(dict(row=q['row'],id=q['id'],factor_tuples=len(opts),hull=h,square=sq,projection=proj,exclusion=condition))
  if len(W)%50==0:print(len(W),flush=True)
 P=read(A/'tensor_final.csv');assert len(W)==len(P)==349
 for w,p in zip(W,P):
  assert all(str(w[c])==p[c]for c in ('row','id','hull')) and str(w['square'])==p['hull_square_rank'];assert w['exclusion']=={'distance interval':'d','parity':'parity','Gram rank or parity':'Gram','projection':'nontransitive','hull square':'square'}[p['reason']]
 put(V/'tensor_independent.csv',W);print(Counter(w['exclusion']for w in W));return len(W)
if __name__=='__main__':
 X=check_factors();print('circulants',X,flush=True);Y=check();dump(V/'tensor_independent.json',dict(autocorrelations=X,checked_rows=Y))
