"""Permutation-invariant hull and, only for trivial hulls, row weights of the orthogonal projector.
These checks exclude equivalence; they cannot prove it. We never infer equality from a shared invariant.
"""
from shared import *
from benchmark import rawinput
from collections import Counter

def hull_invariants(B,n):
 # B is a basis of a code or its dual. A vector belongs to the hull iff orthogonal to every basis vector.
 E={};K=[]
 for x in B:
  y=sum(1<<j for j,t in enumerate(B)if (x&t).bit_count()%2)
  while y and y.bit_length() in E:
   z,v=E[y.bit_length()];y^=z;x^=v
  if y:E[y.bit_length()]=y,x
  else:K.append(x)
 assert len(rref(K,n))==len(K) and all(orth(v,B)for v in K)
 return E,K

def projector(E,B,n,dual):
 # Orthogonal projection to C of each unit. For a basis B of C^perp, subtract its own projection.
 assert len(E)==len(B);w=[]
 for j in range(n):
  y=sum((1<<l)for l,b in enumerate(B)if (b>>j)&1);c=0
  while y:
   t,z=E[y.bit_length()];y^=t;c^=z
  assert orth((1<<j)^c,B);p=c^(1<<j) if dual else c;w.append((int((p>>j)&1),p.bit_count()))
 return Counter(w)

def hull_weights(K):
 assert 0<len(K)<=10
 V=[0]
 for r in K:V+=[r^x for x in V]
 return Counter(x.bit_count()for x in V)

def profile(B,n,j):
 # Puncture at one coordinate in the support of the unique nonzero hull vector. Equivalent codes give equal multisets.
 p=[(v&((1<<j)-1))|((v>>(j+1))<<j)for v in B];assert len(rref(p,n-1))==len(p)
 E,K=hull_invariants(p,n-1);assert not K
 return sorted(projector(E,p,n-1,False).items())

def check_single(B,G,K,J,n):
 # Compare C^perp in both cases. Derive a basis of control parity checks from its G.
 C=rref(G,n);piv=[g.bit_length()-1 for g in C];Z=[]
 for i in range(n):
  if i not in piv:Z.append((1<<i)+sum(1<<p for p,g in zip(piv,C)if (g>>i)&1))
 assert len(rref(Z,n))==n-len(G) and all(orth(v,G)for v in Z)
 j=(K[0]&-K[0]).bit_length()-1
 sig=profile(B,n,j);seen=[]
 for x in range(n):
  if not (J[0]>>x)&1:continue
  q=profile(Z,n,x)
  if q==sig:return False,j,[]
  seen.append(x)
 return True,j,seen

def run():
 T=read(D/'evidence_status.csv');Z=zipfile.ZipFile(D/'controls_275.zip');f=[];memo={}
 for r in T:
  n,k=map(int,(r['n'],r['k']));h1=h2=a1=a2='';reason=''
  if int(r['control_d_excluded']):reason='distance interval'
  elif int(r['contains_odd']):reason='parity'
  else:
   H=matrix(rawinput(r),n);B=rref(H,n);assert len(B)==n-k;E,K=hull_invariants(B,n);h1=len(K)
   if (n,k)not in memo:
    raw=Z.read('G_%d_%d.bits'%(n,k));u=(n+7)//8;G=[int.from_bytes(raw[j:j+u],'little')for j in range(0,len(raw),u)];assert len(rref(G,n))==k;memo[n,k]=G,hull_invariants(G,n)
   G,(F,J)=memo[n,k];h2=len(J)
   if h1!=h2:reason='hull dimension'
   elif h1==0:
    a1=sorted(projector(E,B,n,True).items());a2=sorted(projector(F,G,n,False).items());reason='orthogonal projection' if a1!=a2 else 'unresolved'
   elif h1<=10:
    a1=sorted(hull_weights(K).items());a2=sorted(hull_weights(J).items());reason='hull weight profile'if a1!=a2 else 'unresolved'
   else:reason='unresolved'
  if reason=='unresolved' and h1==h2==1:
   separated,j,comp=check_single(B,G,K,J,n)
   if separated:reason='punctured dual projection';a1='coordinate %d (0 based)'%j;a2='all %d hull positions, no match'%len(comp)
  f.append(dict(row=r['row'],id=r['id'],n=n,k=k,control_d=r['control_d'],fixed_coordinates_different=1,first_separating_invariant=reason,not_equivalent=int(reason!='unresolved'),hull_original=h1,hull_control=h2,aux_original=a1,aux_control=a2))
 put(A/'structural_tests.csv',f);hist=Counter(x['first_separating_invariant']for x in f);print(hist);print('remain',[(r['id'],r['hull_original'])for r in f if not r['not_equivalent']][:10]);dump(V/'invariants.json',hist)
if __name__=='__main__':run()
