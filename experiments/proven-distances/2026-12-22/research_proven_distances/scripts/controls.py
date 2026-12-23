"""Deterministic control family. Uses the published BCH/Vandermonde bound, shortening and subcodes.
No distances from databases; upper word is an indicator of a coordinate subspace by construction.
"""
from shared import *
import sys,struct

def mul(x,y,P):
 z=0
 while y:
  if y&1:z^=x
  x=x*2
  if x.bit_length()>=P.bit_length():x^=P
  y>>=1
 return z

def field(m):
 for P in range((1<<m)+1,1<<(m+1),2):
  x=1;L=[]
  for i in range(2**m-1):
   L.append(x);x=mul(x,2,P)
   if x==1:break
  if len(set(L))==2**m-1 and x==1:return P,L
 raise ValueError(m)

def points(n,m,D):
 return list(range(D))+sorted(range(D,1<<m),key=lambda j:sha(f'shad-points-v2:{n}:{D}:{j}'.encode()))[:n-D]

def check_rows(n,m,P,D):
 # Points are the m-bit coefficient vectors in the polynomial basis; retain the fixed d-flat, permute candidates for all other points.
 H=[(1<<n)-1];a=points(n,m,D);squares=[mul(x,x,P)for x in a]
 for j in range(1,D-1,2):
  for b in range(m):H.append(sum(((x>>b)&1)<<i for i,x in enumerate(a)))
  if j+2<D-1:a=[mul(x,y,P) for x,y in zip(a,squares)]
 return H

def reduce_rows(H):
 piv={}
 for x in H:
  while x and (i:=x.bit_length()-1) in piv:x^=piv[i]
  if x:piv[x.bit_length()-1]=x
 return sorted(piv.items())

def make(n,k,P,m,D):
 H=check_rows(n,m,P,D);v=(1<<D)-1;assert orth(v,H);piv=reduce_rows(H);assert n-len(piv)>=k
 mask=((1<<n)-1)^sum(1<<i for i,x in piv);A=mask.to_bytes((n+7)//8,'little');name=f'BCH-control-v2:{n}:{k}:{D}:';width=len(A)
 for attempt in range(12):
  seed=name+str(attempt);S=hashlib.shake_256(seed.encode()).digest(width*(k-1));G=[v]
  for j in range(k-1):
   u=int.from_bytes(S[j*width:(j+1)*width],'little')&mask
   for i,x in piv:
    if (u&x).bit_count()&1:u|=1<<i
   G.append(u)
  if len(reduce_rows(G))<k:continue
  # first 128 coordinates of each generator column give a sufficient distinctness check
  cols=colvec(G[:128],n)
  if 0 not in cols and len(set(cols))==n:break
 else:raise AssertionError((n,k))
 assert all(orth(g,H)for g in G)
 # Blind the distinguished row by reversible row additions; upper witness is still available to the verifier.
 mix=random.Random(sha((seed+':mix').encode()));idx=list(range(k));mix.shuffle(idx)
 for i in idx:
  if i and mix.getrandbits(1):G[0]^=G[i]
 for i in range(1,k):
  if mix.getrandbits(1):G[i]^=G[0]
 mix.shuffle(G);assert min(g.bit_count()for g in G)>D
 return G,n-len(piv),seed

def run():
 pairs=sorted({(int(r['n']),int(r['k']))for r in read(D/'benchmark.csv')});out=[];fields={};zname=D/'controls_275.zip'
 with zipfile.ZipFile(zname,'w',compression=zipfile.ZIP_STORED)as z:
  for i,(n,k) in enumerate(pairs):
   m=(n-1).bit_length()
   if m not in fields:fields[m]=field(m)[0]
   P=fields[m];d=max(1<<s for s in range(2,m)if n-1-m*((1<<s)//2-1)>=k);G,K,seed=make(n,k,P,m,d)
   name=f'G_{n}_{k}.bits';raw=b''.join(g.to_bytes((n+7)//8,'little')for g in G);info=zipfile.ZipInfo(name,(2026,12,22,0,0,0));info.create_system=3;info.external_attr=0o644<<16;z.writestr(info,raw)
   out.append(dict(n=n,k=k,r=n-k,R=k/n,d=d,delta=d/n,field_m=m,polynomial_hex=hex(P),check_rows=1+m*(d//2-1),ambient_K=K,seed=seed,archive_member=name,sha256=sha(raw),grade='A1+A2',witness='first_d_coordinates',ones=sum(x.bit_count()for x in G)))
   if i%50==0:print('done',i+1,flush=True)
 put(D/'controls.csv',out);print('control set',len(pairs),collections.Counter(x['d'] for x in out),zname.stat().st_size)
if __name__=='__main__':run()
