"""Stand-alone audit of the published *old instances*. No solver, generator, website or package needed.
Python >=3.10, without -O. Pass an optional ZIP argument when using the verifier outside this tree.
"""
from pathlib import Path
import sys,json,hashlib,zipfile,math,collections

def rank(A):
 piv={}
 for c in A:
  while c:
   i=c&-c
   if i not in piv:piv[i]=c;break
   c^=piv[i]
 return len(piv)

def cols(A,n):
 assert A and all(0<=x<1<<n for x in A)
 v=[tuple((h>>j)&1 for h in A)for j in range(n)];assert all(map(any,v));return len(set(v))==n

def even(H,n,k):return rank(H+[(1<<n)-1])==n-k

def cyclic(s,H,n,k):
 assert s['height']==1 and math.gcd(n,s['step'])==1
 assert (n,s['alpha'],s['field_modulus'])==(255,2,285)
 assert sorted(s['perm'])==list(range(n));g=int(s['g_octal'],8);assert g.bit_length()==n-k+1 and g%2
 X=(1<<n)|1
 while X.bit_length()>=g.bit_length():X^=g<<(X.bit_length()-g.bit_length())
 assert not X
 # 2 is primitive: its orbit exhausts all nonzero residues, so the quotient is a field.
 e=[1]
 for _ in range(255):
  x=e[-1]*2;e.append(x^285 if x>255 else x)
 assert set(e[:-1])==set(range(1,256))and e[-1]==1
 for i in range(s['width']):
  t=(s['first']+i*s['step'])%n;v=0
  for j in range(n):
   if g&(1<<j):v^=e[t*j%n]
  assert not v
 # All shifts are independent by degree. Orthogonality to H and dimensions prove identity.
 for j in range(k):
  c=sum(1<<s['perm'][i] for i in range(j,n)if g&(1<<(i-j)))
  assert all((h&c).bit_count()%2==0 for h in H)
 return s['width']+1

def product(s,H,n,k):
 a,b,x,y,p=[s[t]for t in ('a','b','X','Y','pi')]
 assert len(p)==a*b==n and sorted(p)==list(range(n))
 assert cols(x,a)and cols(y,b) and k==(a-rank(x))*(b-rank(y))
 # Recompute the dual of the product without reconstructing the random number generator.
 R=[sum(1<<p[u*b+j]for j in range(b)if h&(1<<j))for h in y for u in range(a)]
 C=[sum(1<<p[j*b+u]for j in range(a)if h&(1<<j))for h in x for u in range(b)]
 assert rank(R+C)==rank(H+R+C)==n-k
 return 3*3

def punctured(s,H,n,k):
 p=s['kept'];m,r=s['m'],s['r'];assert len(p)==len(set(p))==n and 0<=min(p)and max(p)<2**m and 0<=r<=m
 polynomials=[v for v in range(2**m) if v.bit_count()<=r];assert len(polynomials)==sum(math.comb(m,j)for j in range(r+1))
 G=[sum(1<<j for j,x in enumerate(p) if v&(~x)==0)for v in polynomials];assert rank(G)==k and all((g&h).bit_count()%2==0 for g in G for h in H)
 return 2**(m-r)-(2**m-n)

def shortened(p,H,n,k):
 # Check each power in the entire consecutive run directly on the actual parity space.
 m=p['m'];a=p['kept'];N=2**m-1;F=p['modulus'];assert F.bit_length()==m+1 and len(a)==len(set(a))==n and min(a)>=0 and max(a)<N
 powers=[1]
 for _ in range(N):
  x=powers[-1]<<1;powers.append(x if x<=N else x^F)
 assert powers[-1]==1 and set(powers[:-1])==set(range(1,N+1))
 rows=[]
 for h in range(1,N):
  T=[powers[h*i%N]for i in a]
  rows=[sum(((x>>b)&1)<<i for i,x in enumerate(T))for b in range(m)]
  if rank(H+rows)>n-k:return h
 raise AssertionError('no stop')

def verify(r,raw):
 assert hashlib.sha256(raw).hexdigest()==r['input_sha256'];n,k=r['n'],r['k'];assert 0<k<n
 H=raw.splitlines();assert all(len(f)==n and set(f)<=set(b'01')for f in H);H=[int(f[::-1],2)for f in H];assert rank(H)==n-k
 T=r['support'];assert len(set(T))==len(T)>0 and min(T)>=1 and max(T)<=n
 for h in H:assert sum((h>>(i-1))&1 for i in T)%2==0
 p=r['proof'];t=p['type']
 if t=='cyclic':L=cyclic(p,H,n,k)
 elif t=='shortened_BCH':L=shortened(p,H,n,k)
 elif t=='punctured_RM':L=punctured(p,H,n,k)
 elif t=='product':L=product(p,H,n,k)
 elif t=='packing2':
  # Include 0 as a dummy column, so unordered pairs account for all errors of weight 1 or 2.
  a=[sum((h>>j&1)<<i for i,h in enumerate(H))for j in range(n)]+[0];b=sorted(a[i]^a[j]for i in range(n+1)for j in range(i));assert b[0]>0 and all(x<y for x,y in zip(b,b[1:]));L=6 if even(H,n,k)else 5
 elif t=='columns':L=(4 if even(H,n,k)else 3)if cols(H,n)else 2
 else:raise ValueError(t)
 assert len(T)==L==r['d'],(r['id'],L,len(T));return t,L

def main():
 if not __debug__:raise SystemExit('Do not disable assertions')
 root=Path(__file__).resolve().parents[1];f=Path(sys.argv[1])if len(sys.argv)>1 else root/'data'/'original_exact.zip';stats=collections.Counter();D=collections.Counter();nk=set();patterns=collections.Counter()
 with zipfile.ZipFile(f)as z:
  a=json.loads(z.read('certificates.json'));assert z.testzip() is None and len(z.namelist())==len(a)+2 and len(a)==len({r['id']for r in a})==len({r['input_sha256']for r in a})
  for r in a:
   t,l=verify(r,z.read('H/'+r['id']+'.txt'));D[l]+=1;stats[t]+=1;nk.add((r['n'],r['k']))
 out=dict(checked=len(a),proved_by=stats,d_counts=D,distinct_nk=len(nk),sha256=hashlib.sha256(f.read_bytes()).hexdigest());print(out)
 if len(sys.argv)==1:(root/'verification/originals.json').write_text(json.dumps(out,indent=2,sort_keys=True)+'\n')
if __name__=='__main__':main()
