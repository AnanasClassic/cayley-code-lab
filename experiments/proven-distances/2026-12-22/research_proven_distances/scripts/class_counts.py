"""Independent count of multiplier orbits by dimension from the binary cyclotomic cosets, not from database d's."""
from shared import *
from collections import Counter
from functools import lru_cache

def counts(n):
 t=n&-n;m=n//t;classes={};reps=[];deg=[]
 for i in range(m):
  if i in classes:continue
  reps.append(i);d=0;j=i
  while j not in classes:classes[j]=len(reps)-1;d+=1;j=2*j%m
  deg.append(d)
 assert sum(deg)==m
 patterns=Counter()
 for a in range(m):
  if math.gcd(a,m)!=1:continue
  act=[classes[a*x%m]for x in reps];assert sorted(act)==list(range(len(reps)));seen=set();cycles=[]
  for i in range(len(reps)):
   if i in seen:continue
   j=i;d=0
   while j not in seen:seen.add(j);assert deg[j]==deg[i];d+=deg[j];j=act[j]
   cycles.append(d)
  patterns[tuple(sorted(cycles))]+=1
 total=[0]*(n+1);den=sum(patterns.values())
 for p,v in patterns.items():
  poly=[1]
  for h in p:
   z=[0]*(len(poly)+h*t)
   for e in range(0,t*h+1,h):
    for i,c in enumerate(poly):z[e+i]+=c
   poly=z
  assert len(poly)==n+1
  for i,c in enumerate(poly):total[n-i]+=c*v
 assert all(q%den==0 for q in total)and total==total[::-1] and total[0]==den
 return [q//den for q in total]

def run():
 T=read(D/'coverage_thresholds.csv');stat={(int(r['n']),int(r['k'])):r for r in T};db=Counter();out=[];types=Counter();t=0;cells=Counter();cases=Counter();fail=[]
 for r in read(D/'strict_database.csv'):db[int(r['n']),int(r['k'])]+=int(r['total'])
 for n in range(2,264):
  c=counts(n)
  for k in range(1,n):
   x=stat.get((n,k));b=c[k];l=db[n,k];assert l<=b,(n,k,l,b)
   if x:
    t+=1;assert b==int(x['total_reported'])and l==int(x['listed'])and (int(x['threshold'])>2 or b==l),(n,k,x,b)
   kind='empty algebraically' if not b else 'count equal' if l==b else 'partial' if l else 'no row'
   flag=str(n)if n in {252,254,255} else ('2..256 normal' if n<=256 else '257..263');types[flag]+=b;cases[flag,kind]+=1;cells[flag]+=l
   out.append(dict(n=n,k=k,orbits_counted=b,rows=l,threshold=x['threshold']if x else '',match_count=kind))
 assert t==len(T);put(A/'class_counts.csv',out);q=dict(matches=t,orbits=dict(types),rows=dict(cells),cells_by_status={':'.join(x):v for x,v in cases.items()},meaning='Not an independent proof of distinctness in the file; counting obstruction only.')
 print(q);dump(V/'class_counts.json',q)
if __name__=='__main__':run()
