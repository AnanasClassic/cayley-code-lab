"""Necessary algebraic signatures of ordinary binary cyclic codes. Never use a distance label.
Compute every possible (rank of Gram form,oddness) for all lengths needed in factorisations.
"""
from tensor_squares import *
from functools import lru_cache

@lru_cache(None)
def all_shapes(n):
 t=n&-n;m=n//t;used=set();reps=[]
 for i in range(1,m):
  if i in used:continue
  q={i};j=(2*i)%m
  while j!=i:q.add(j);j=(2*j)%m
  q.update({(-x)%m for x in q});used.update(q);reps.append(len(q))
 assert len(used)==m-1
 # Apart from the trivial root, reciprocal orbits of size 2e (paired) or e (self-reciprocal).
 # A reciprocal block of total length L=e*t (or L=2e*t) contributes min(u,L-u) to the hull.
 # Dimension steps are in degrees e, not the complete length of a reciprocal pair.
 blocks=[];used={0}
 for i in range(1,m):
  if i in used:continue
  r=1;j=2*i%m
  while j!=i:r+=1;j=2*j%m
  q={i*pow(2,v,m)%m for v in range(r)};q|={-j%m for j in q};used.update(q);blocks.append((r,len(q)*t))
 assert [a*t for a in reps]==[l for e,l in blocks] and sum(l for e,l in blocks)+t==n
 out={}
 for odd in (0,1):
  dp={u:1<<min(u,t-u)for u in ([t]if odd else range(t))}
  for e,L in sorted(blocks,key=lambda x:x[1]//x[0]):
   nxt=defaultdict(int)
   for b in range(0,L+1,e):
    z=min(b,L-b)
    for a,h in dp.items():nxt[a+b]|=h<<z
   dp=nxt
  for k,H in dp.items():
   if 0<k<n:
    assert H.bit_length()-1<=min(n-k,k)
    out[k,odd]=H
 return out

@lru_cache(None)
def table(n,k):return {(k-h,o) for o in (0,1) for h in range(min(k,n-k)+1) if all_shapes(n).get((k,o),0)>>h&1}

def pairlist(n,k,g):
 return [(a,u,b,v) for (a,u),(b,v) in options(n,k)if 0<u<a and 0<v<b and (a,u)in g and(b,v)in g]

def allowed(n,k,opts,odd,rho):
 # Filter by oddness first; avoid multiplying all signatures for every option.
 l=[];check=0
 for a,u,b,v in opts:
  for p,o in table(a,u):
   if not p and rho or p and rho%p:continue
   for q,w in table(b,v):
    if p*q==rho and o*w==odd:l.append((a,u,p,b,v,q))
 return sorted(set(l))

def is_odd(opts,odd):
 return any(any(p[1]*q[1]==odd for p in table(a,u)for q in table(b,v)) for a,u,b,v in opts)

def dims(a,i):return range(i,min(a,i*(i+1)//2)+1)
def square_test(t,s):
 a,u,x,b,v,y=t
 if x*y==0:i,j=u,v
 elif x==u:i,j=u,v-y
 elif y==v:i,j=u-x,v
 else:return True
 return any(s%z==0 and s//z in dims(b,j) for z in dims(a,i))

def test(r,opts,memo):
 n,k=nk(r);h=rho=sq='';e='';why='no cyclic factors';s=[]
 if opts:
  odd=int(r['contains_odd']);pid=r['parent'];why='parity'
  if is_odd(opts,odd):
   if pid not in memo:
    H=matrix(rawinput(r),n);B=H if len(H)==n-k else list(rref(H,n));assert len(B)==n-k
    E,K=hull_invariants(B,n);memo[pid]=(B,K,E,{})
   B,K,E,aux=memo[pid];h=len(K);rho=k-h;pot=allowed(n,k,opts,odd,rho);why='Gram'
   if pot:
    why='open';s=pot
    if not h:
     if 'projection'not in aux:aux['projection']=sorted(projector(E,B,n,True))
     if len(aux['projection'])>1:why='projection';e=str(aux['projection'][:2]);s=[]
    else:
     col=Counter(colvec(K,n));mm=sorted(set(col.values()))
     if col[0]:why='hull support';e=col[0];s=[]
     elif len(mm)>1:why='column mult';e=str(mm[:2]);s=[]
     else:
      if 'sq'not in aux:aux['sq']=square(K)
      sq=aux['sq'];s=[t for t in s if square_test(t,sq)]
      if not s:why='square'
 return dict(row=r['row'],id=r['id'],parent=r['parent'],n=n,k=k,h=h,gram=rho,square=sq,options=len(opts),first=why,aux=e,candidates=len(s),example=str(s[0]) if s else ''),s

def run():
 T=read(D/'evidence_status.csv');P=read(A/'coverage_by_pair.csv');G={nk(r)for r in read(D/'strict_database.csv')};sums={};mem={};cand=[];z=[]
 for p in P:
  n,k=nk(p)
  for A1,A2 in options(n,k):
   for a,u in (A1,A2):
    if 0<u<a:z.append((a,u))
 G0={p for p in set(z) if table(*p)};assert (G&set(z))<=G0
 put(A/'factor_shapes.csv',(dict(n=a,k=u,gram=v,odd=o,D20_cell=int((a,u)in G))for a,u in sorted(G0)for v,o in sorted(table(a,u))))
 for tag,g in [('D20_cells',G),('all_cyclic',G0)]:
  R=[]
  for j,r in enumerate(T,1):
   l=pairlist(*nk(r),g);d,cs=test(r,l,mem);R.append(d)
   if d['candidates']:cand+=[dict(source=tag,row=j,id=r['id'],a=a,u=u,x=x,b=b,v=v,y=y)for a,u,x,b,v,y in cs]
   if j%100==0:print(tag,j,Counter(x['first']for x in R),flush=True)
  put(A/('blind_'+tag+'.csv'),R);summary=dict(rows=len(R),nk=sum(bool(pairlist(*nk(p),g))for p in P),reasons=Counter(t['first']for t in R),open=sorted(set(t['parent']for t in R if t['candidates'])))
  print(tag,summary,flush=True);sums[tag]=summary
 if cand:put(A/'blind_open.csv',cand)
 dump(V/'tensor_blind.json',sums)
if __name__=='__main__':run()
