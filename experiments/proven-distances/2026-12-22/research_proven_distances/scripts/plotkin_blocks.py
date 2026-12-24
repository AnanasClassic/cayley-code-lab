"""57 geometric coincidences with one fixed construction: unmodified (u,u+v), U,V in S.
Test necessary conditions only. No minimum-distance computation or change to the primary status table.
"""
from tensor_squares import complement
from structure import *
from label_audit import two_errors
from collections import defaultdict
from verify_originals import rank

def linear_actions(G,n):
 # RREF of dual of Schur square exhibits 62 disjoint blocks intrinsically.
 W=complement([a&b for j,a in enumerate(G)for b in G[:j+1]],n);k=len(G)
 assert len(W)==62 and all(z.bit_count()==8 for z in W) and sum(W)==(1<<n)-1
 cols=colvec(G,n);groups=[[cols[i] for i in range(n)if w>>i&1]for w in W];assert len(set(cols))==n
 # Existence of a linear map T preserving each of 62 spans (4-dimensional subspaces).
 # Use one unknown 4x4 matrix per block. Its images must respect all linear relations.
 B=[rref(a,k)for a in groups];assert all(len(u)==4 for u in B);full=[t for b in B for t in b];r=len(full);assert rank(full)==k
 R=complement(colvec(full,k),r);assert len(R)==r-k
 equations=[]
 for z in R:
  # for every relation, the images must sum to 0 in k coordinates
  words=[]
  for i in range(r):words.extend(B[i//4]if z>>i&1 else [0]*4)
  equations+=colvec(words,k)
 one=sum(1<<(4*i+(i%4))for i in range(r));assert orth(one,equations);rk=rank(equations)
 return dict(blocks=len(W),block_size=8,basis_entries=r,relations=len(R),variables=r*4,equations=len(equations),rank=rk,nullity=r*4-rk)

def check196(t,H,G):
 # T is the punctured RM(4,9). Its dual embeds in RM(4,9) by zero insertion.
 assert t['id']=='common481000';c=json.load(open(D/'structural_certificates.json'))[t['id']];assert c['r']==4 and c['m']==9
 assert len(set(c['kept']))==392 and set(c['kept'])<=set(range(512))
 M=[sum(1<<i for i,x in enumerate(c['kept']) if x&v==v)for v in range(512)if v.bit_count()<=4];assert len(M)==rank(M)==256 and all(orth(y,H)for y in M)
 # If d(C)>=5, the only V left with odd words, d(V)>=5 in S and compatible k(U),d(U) are these.
 z=zipfile.ZipFile(CACHE/'15m/cyclicCodeDatabase-2026-12-20.zip');bits=(D/'strict_mask.bin').read_bytes();facts=[]
 with z.open('cyclicCodeDatabase.txt')as fp:
  for i,s in enumerate(fp):
   if s.startswith(b'[197,'):break
   if not s.startswith(b'[196,') or not bits[i//8]>>(i%8)&1:continue
   a,v=s.split(b'] poly=');n,k,d=map(int,a[1:].split(b','));g=int(v.split()[0],8)
   if k not in (85,88,91)or d!=6 or g.bit_count()%2==0:continue
   assert g.bit_length()==197-k and not rem((1<<196)+1,g)
   Q=[g<<j for j in range(k)];assert not two_errors(Q,196)
   facts.append(dict(line=i+1,n=n,k=k,d=d,octal=oct(g)[2:],odd=1,dual_corrects_two=0))
 assert len(facts)==6;put(V/'plotkin196.csv',facts)

def run():
 P={(r['n'],r['k'])for r in read(A/'construction_examples.csv') if r['scenario']=='S' and r['op']=='plotkin'};assert len(P)==45
 by=defaultdict(list)
 for r in read(D/'factor_gram.csv'):by[int(r['n']),int(r['k'])].append([int(r[q])for q in ('d','rank','odd','rows')])
 out=[];eqs={}
 for t,z in zip(read(D/'evidence_status.csv'),read(D/'verified_intervals.csv')):
  if (t['n'],t['k'])not in P:continue
  n=int(t['n']);m=n//2;k=int(t['k']);odd=int(t['contains_odd']);L,U=map(int,[z['proved_lower'],z['proved_upper']]);assert n==2*m and t['id']==z['id']
  raw=rawinput(t);assert sha(raw)==t['sha256'];H=rref(matrix(raw,n),n);assert len(H)==n-k;E,K=hull_invariants(H,n);rho=k-len(K);why=aux='';iset='';proof2='';after=''
  if not K:
   pp=projector(E,H,n,True)
   if any(w%m for w in pp.values()):why='projection';aux=str(sorted(pp.items())[:3])
  else:
   cc2=Counter(colvec(K,n));un=Counter({0:cc2.pop(0,0)})
   for r in cc2.values():un[r]+=r
   if any(w%m for w in un.values()):why='hull column orbits';aux=str(sorted(un.items()))
  if not why:
   # Gram is [[0,X],[X^t,VV^t]]. Nonzero rows first block have support in last b columns.
   proof2=int(two_errors(H,n));local=max(5 if proof2 else 1,L);candidates=[];pot=[]
   for a in range(1,k):
    b=k-a
    for x,i,u,c in by[m,a]:
     for y,r,v,d in by[m,b]:
      if v!=odd or not local<=min(2*x,y)<=U:continue
      pot.append((a,b,x,y))
      if r<=rho<=min(2*b,r+2*a):candidates.extend([(a,b,x,y)]*(c*d))
   after=len(candidates);iset=str(sorted(set(candidates))[:5])
   if not pot:why='parity or interval'
   elif not candidates:why='Gram bound'
   else:
    G=complement(H,n)
    if n==392:
     assert {(b,y)for a,b,x,y in candidates}=={(85,6),(88,6),(91,6)}
     check196(t,H,G);why='dual RM bound'
    elif n==496:
     eqs=linear_actions(G,n);print('action',eqs);assert eqs['nullity']==1;why='block actions'
    else:raise ValueError((t['id'],after))
  out.append(dict(row=t['row'],id=t['id'],n=n,k=k,odd=odd,gram=rho,why=why,witness=aux,two_correctable_extra=proof2,after_Gram=after,sample_iset=iset))
 assert len(out)==57
 put(A/'plotkin_exclusions.csv',out);counts=Counter(r['why']for r in out);print(counts);dump(V/'plotkin.json',dict(exclusions=counts,H8=eqs))
if __name__=='__main__':run()
