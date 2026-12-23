"""Finite general upper bounds, no search or asymptotic approximation."""
from shared import *
from collections import Counter

def rad(n,k,m):
 c=v=1;r=0
 if m>=1<<k:return -1,0
 while True:
  c=c*(n-r)//(r+1)
  if m*(v+c)>=1<<k: # strict for Navon; caller adjusts k via own Hamming computation
   return r,v
  r+=1;v+=c

def inertia(n,r,x):
 # First failed leading minor of xI - A, symmetric radial restriction, implies lambda>=x.
 a=1;b=x
 if b<=0:return 1
 for j in range(1,r+1):
  a,b=b,x*b-j*(n+1-j)*a
  if b<=0:return j+1
 return 0

def bound(n,k):
 def threshold(test):
  a,b=1,n+1
  while a+1<b:
   m=(a+b)//2
   if test(m):b=m
   else:a=m
  return a
 def gr(w):
  s=w.bit_length();return sum(1+((w-1)>>j)for j in range(min(s,k)))+max(0,k-s)>n
 g=threshold(gr);S=1;c=1;t=0
 while S<=(1<<(n-k)):
  c=c*(n-t)//(t+1);S+=c;t+=1
 h=2*t
 # First t with V>2^(n-k) implies d<=2t.
 r,v=rad(n,k,n);lp=threshold(lambda w:inertia(n,r,n-2*w+1))if r>=0 else n
 return dict(n=n,k=k,Singleton=n-k+1,Griesmer=g,Hamming=h,Navon=lp,r=r,vol=v,minor=inertia(n,r,n-2*lp-1)if r>=0 else '',best=min(g,h,lp,n-k+1))

def run():
 R=read(D/'evidence_status.csv');U=read(A/'upper_augmented.csv');B={nk:bound(*nk)for nk in sorted(set((int(r['n']),int(r['k']))for r in R))};pairs=[];f=Counter();z=Counter()
 for r,q in zip(R,U):
  assert r['row']==q['row'];nk=int(r['n']),int(r['k']);b=B[nk];m=b['best'];assert int(r['lower'])<=m and (not r['label'] or int(r['label'])<=m);x=int(q['augmented_U']);y=int(q['internal_U']);pairs.append(dict(row=r['row'],id=r['id'],upper_global=m,archive_U=x,final_U=min(x,m)));f['tightens_primary']+=int(m<y);f['tightens_augmented']+=int(m<x);f['new_exact']+=int(m==int(r['lower']) and m<x)
  if x>m:z[r['panel']]+=1
 put(A/'finite_limits.csv',B.values());put(A/'universal_check.csv',pairs);dump(V/'finite.json',dict(f,panels=z));print(f,z)
if __name__=='__main__':run()
