"""Finish the exclusions using only necessary conditions on dimensions of coordinatewise squares."""
from tensor_audit import *
from verify_originals import rank

def complement(H,n):
 R=rref(H,n);piv=[x.bit_length()-1 for x in R];G=[(1<<j)|sum(1<<p for p,x in zip(piv,R)if x>>j&1)for j in range(n)if j not in piv];assert len(G)==n-len(R) and all(orth(v,H)for v in G);return G

def square(X):return rank(x&y for j,x in enumerate(X)for y in X[:j+1])

def check():
 T=defaultdict(set)
 for r in read(D/'factor_gram.csv'):T[nk(r)].add(tuple(int(r[c])for c in ('d','rank','odd')))
 E=read(A/'tensor_exclusions.csv');R={r['row']:r for r in read(D/'evidence_status.csv')};out=[];stats=[]
 for t in E:
  t.update(hull_square_rank='',tensor_ruled_out=t['excluded'],reason=t['first_exclusion'])
  if int(t['excluded']):continue
  q=R[t['row']];n,k=nk(t);H=matrix(rawinput(q),n);G=complement(H,n);ev,K=hull_invariants(G,n);assert len(K)==int(t['hull']);sq=square(K);d={int(x)for x in t['d_prior_to_transitivity'].split()};o=int(t['contains_odd']);rho=int(t['gram_rank']);poss=0
  for (a,u),(b,v)in options(n,k):
   for e,x,s in sorted(T.get((a,u),[])):
    for f,y,m in sorted(T.get((b,v),[])):
     if e*f not in d or x*y!=rho or s*m!=o:continue
     # If the second Gram form is nondegenerate, the radical is rad(C1) tensor C2, and symmetrically.
     # If one form vanishes, the radical is the full product. No other case is needed here.
     if not x*y:i,j=u,v
     elif y==v:i,j=u-x,v
     elif x==u:i,j=u,v-y
     else:raise ValueError((x,y,u,v))
     assert i*j==len(K);lim=lambda n,k:min(n,k*(k+1)//2);I,J=lim(a,i),lim(b,j)
     # The independent factors sit over F2; X*X contains X. Their dimensions are between i and I, j and J.
     assert not any(sq%z==0 and j<=sq//z<=J for z in range(i,I+1)),(q['id'],sq,a,b)
     stats.append(dict(row=t['row'],id=t['id'],n=n,k=k,h=len(K),sq=sq,a=a,u=u,b=b,v=v,dA=e,dB=f,rankA=x,rankB=y,i=i,I=I,j=j,J=J,upper_product=I*J,obstruction='upper'if sq>I*J else 'factorization'));poss+=1
  assert poss;t.update(hull_square_rank=sq,tensor_ruled_out=1,reason='hull square')
 assert len(E)==349 and all(int(t['tensor_ruled_out']) for t in E)
 put(A/'tensor_final.csv',E);put(V/'square_check.csv',stats);h=Counter(t['reason']for t in E);print(h);dump(V/'tensor_final.json',dict(rows=len(E),excluded=349,parents=len(set(t['parent']for t in E)),nk=len(set(nk(t)for t in E)),first_reason=h,second_pass=len(stats)))
if __name__=='__main__':check()
