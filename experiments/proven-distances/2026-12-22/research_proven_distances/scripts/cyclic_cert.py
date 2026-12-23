"""Elementary BCH and Hartmann–Tzeng lower certificates for named, published cyclic subspaces only."""
from shared import *
from controls import field,mul
from functools import lru_cache
@lru_cache(None)
def nth(n):
 m=1
 while 2**m%n!=1:m+=1
 poly,L=field(m);return poly,L[::len(L)//n]

def roots(poly,n,P,a):
 S=[i for i in range(n)if poly>>i&1];Z=[]
 for i in range(n):
  v=0
  for j in S:v^=a[(i*j)%n]
  if v==0:Z.append(i)
 return set(Z)

def ht(n,Z):
 # Rectangles of roots with unit steps in both axes; BCH is the case h=1.
 units=[t for t in range(1,n) if math.gcd(t,n)==1];streak={};best=(0,0,0,0,0,0);H=[]
 for t in units:
  runs=[0]*n
  for e in Z:
   if (e-t)%n in Z:continue
   w=1
   while (e+w*t)%n in Z:w+=1
   for j in range(w):runs[(e+j*t)%n]=w-j
   best=max(best,(w+1,w,1,e,t,1))
  streak[t]=runs
 bch=best
 for t in units:
  runs=streak[t];L=max(runs)
  for e in Z:
   if 2*runs[e]<=best[0]:continue
   for a in units:
    r=runs[e]
    for h in range(2,r+1):
     r=min(r,runs[(e+(h-1)*a)%n])
     if r<h:break
     if r+h>best[0]:best=(r+h,r,h,e,t,a)
 return bch,best

def run():
 rows=read(D/'benchmark.csv');v=read(D/'duplichan_v102_crosswalk.csv');codes=sorted({int(r['source_row'])for r in rows if r['source']=='D102'});print(collections.Counter(v[j-1]['n']for j in codes));certs=[]
 for j in codes:
  r=v[j-1];n,k,g=map(int,(r['n'],r['k'],int(r['octal'],8)));P,a=nth(n);Z=roots(g,n,P,a);assert len(Z)==n-k;bch,best=ht(n,Z);b=2 if 0 in Z else 1
  if b==2 and g.bit_count()%4==0 and all(((g<<l)&g).bit_count()%2==0 for l in range(1,k)):b=4
  L=b*((best[0]+b-1)//b);ub=min(int(t['U'])for t in rows if t['source_row']==str(j));assert L<=ub
  certs.append(dict(row102=j,n=n,k=k,g_octal=r['octal'],field_modulus=P,alpha=a[1],bch=bch[0],ht=best[0],width=best[1],height=best[2],first=best[3],step=best[4],step2=best[5],verified_divisor=b,L=L,U=ub,closed=int(L==ub)))
  if len(certs)%30==0:print('done',len(certs),flush=True)
 put(D/'cyclic_bounds.csv',certs);print('n',len(certs),'bch',sum(r['bch']==r['U']for r in certs),'ht',sum(r['ht']==r['U']for r in certs),'div',sum(r['closed']for r in certs),'ht>bch',sum(r['ht']>r['bch']for r in certs));
if __name__=='__main__':run()
