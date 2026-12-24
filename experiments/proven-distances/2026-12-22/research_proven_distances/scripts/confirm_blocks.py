"""Independent checks of the strongest direct-sum and Plotkin exclusions.
Rebuild the cubic coordinate-conditioned equations directly in the k-by-k unknown ambient map.
"""
from confirm_tensor import *
from blind_confirm import cols
from itertools import combinations

def rank_lsb(X):
 b={}
 for x in X:
  while x:
   i=x&-x
   if i in b:x^=b[i]
   else:b[i]=x;break
 return len(b)

def unique2(G,n):
 c=cols(G,n);occ={0};occ.update(c)
 if len(occ)!=n+1:return False
 for a,b in combinations(c,2):
  if a^b in occ:return False
  occ.add(a^b)
 return True

def endomorphisms(G,n):
 k=len(G);W=null_basis([x&y for x in G for y in G if x>=y],n);assert len(W)==62
 assert all(w.bit_count()==8 for w in W) and not any(u&v for u,v in combinations(W,2));T=cols(G,n);assert len(set(T))==n
 def constraints():
  for w in W:
   E=[t for j,t in enumerate(T)if w>>j&1];U=null_basis(E,k);assert len(U)==k-4
   for v in E:
    for r in U:
     assert not (v&r).bit_count()%2
     yield sum(v<<(k*j) for j in range(k) if r>>j&1)
 d=rank_lsb(constraints());assert d==k*k-1
 return dict(vars=k*k,rank=d,nullity=k*k-d)

def run():
 T=read(D/'evidence_status.csv');Z=read(D/'verified_intervals.csv');S=read(D/'strict_examples.csv');cells={(int(t['n']),int(t['k']))for t in read(D/'strict_database.csv')};shapes={(int(t['n']),int(t['k']))for t in S};assert shapes<=cells
 M=read(A/'direct_components.csv');assert len(M)==671;assert not any(int(t['possible_copy_gcd'])!=1 for t in M)
 true=[];dead=[]
 for r in M:
  if int(r['components'])>1:
   b=list(zip(map(int,r['lengths'].split(',')),map(int,r['dims'].split(','))))
   if any(y==0 for x,y in b):dead.append(int(r['row']));continue
   assert len(b)==2 and all(u not in cells for u in b);true.append(int(r['row']))
 C=defaultdict(list)
 for r in read(D/'factor_gram.csv'):
  C[int(r['n']),int(r['k'])].append(tuple(int(r[c])for c in ('d','rank','odd')))
 inputs=read(A/'plotkin_exclusions.csv');ids=set();ppt=[];p196=read(V/'plotkin196.csv');assert len(p196)==6
 for r in p196:
  g=int(r['octal'],8);n=int(r['n']);k=int(r['k']);assert n==196 and k in [85,88,91]and g.bit_length()==n-k+1 and g.bit_count()%2
  assert not unique2([g<<j for j in range(k)],n)
 for r in T:
  n,k=map(int,(r['n'],r['k']));m=n//2
  opts=[(u,k-u) for u in range(1,k)if (m,u)in shapes and(m,k-u)in shapes]
  if n%2 or not opts:continue
  q=int(r['row']);z=Z[q-1];ids.add(q);raw=rawinput(r);assert sha(raw)==r['sha256'];H=[int(v,2)for v in raw.splitlines()];G=null_basis(H,n);assert len(G)==k;K=null_basis(H+G,n);rho=k-len(K);odd=int(not orth((1<<n)-1,G));src=next(x for x in inputs if int(x['row'])==q);why=src['why'];assert rho==int(src['gram'])and odd==int(src['odd'])
  if why=='projection':
   assert not K
   # Extend identity on C by zero on its complement. Solve for each unit in the joint basis.
   E={}
   for v,u in [(x,x)for x in G]+[(x,0)for x in H]:
    while v and v&-v in E:
     a,b=E[v&-v];v^=a;u^=b
    if v:E[v&-v]=v,u
    else:assert not u
   F=Counter()
   for j in range(n):
    x=1<<j;y=0
    while x:
     u,w=E[x&-x];x^=u;y^=w
    F[y.bit_count(),y>>j&1]+=1
   assert any(c%m for c in F.values())
  elif why=='hull column orbits':
   y=cols(K,n);d=Counter(y);u=Counter((v==0,d[v])for v in y);assert any(c%m for c in u.values())
  else:
   L,U=map(int,(z['proved_lower'],z['proved_upper']));p=unique2(H,n);assert int(p)==int(src['two_correctable_extra'])
   pairs={(a,b,x,y,s)for a,b in opts for x,i,u in C[m,a] for y,s,o in C[m,b] if o==odd and min(2*x,y)<=U and min(2*x,y)>=L and (not p or min(2*x,y)>=5)}
   final={(a,b,x,y)for a,b,x,y,s in pairs if rho>=s and rho-s<=2*a and 2*b>=rho}
   if why=='parity or interval':assert not pairs
   elif why=='Gram bound':assert not final
   elif why=='dual RM bound':assert final=={(165,91,4,6),(168,88,4,6),(171,85,4,6)}
   elif why=='block actions':actions=endomorphisms(G,n)
   else:raise AssertionError
  ppt.append(q)
 assert ids=={int(r['row'])for r in inputs} and len(ids)==len(ppt)==57
 q=dict(nonzero_direct_sums=true,zero_positions=dead,independent_plotkin=len(ppt),H8_ambient=actions);print(q);dump(V/'confirm_blocks.json',q)
if __name__=='__main__':run()
