"""Check identity under direct sums: canonical coordinate components from systematic checks.
Independent of label, choice of information set and permutation. No minimum-distance computation.
"""
from shared import *
from benchmark import rawinput
from collections import Counter

def groups(H,n,k):
 B=rref(H,n);assert len(B)==n-k
 # Connected components by closing each support under intersection with pending components.
 # A disjoint union basis orders supports exactly by maximal direct summands.
 pending=list(B);blocks=[];uncovered=(1<<n)-1
 while pending:
  x=pending.pop()
  while True:
   unused=[];y=x
   for row in pending:
    if row&y:y|=row
    else:unused.append(row)
   pending=unused
   if y==x:break
   x=y
  assert x and x&uncovered==x
  uncovered^=x;blocks.append((x.bit_count(),x.bit_count()-sum(bool(e&x)for e in B)))
 blocks.extend([(1,1)]*uncovered.bit_count());assert sum(d for l,d in blocks)==k and sum(l for l,d in blocks)==n
 return sorted(blocks)

def run():
 T=read(D/'evidence_status.csv');memo={};result=[];cnt=Counter()
 for z in T:
  n,k=int(z['n']),int(z['k']);p=z['space']
  if p not in memo:
   raw=rawinput(z);assert sha(raw)==z['sha256'];H=matrix(raw,n);assert p==chkhash(rref(H,n),n)
   memo[p]=groups(H,n,k)
  b=memo[p];cnt[len(b)]+=1
  result.append(dict(row=z['row'],id=z['id'],n=n,k=k,components=len(b),lengths=','.join(str(a)for a,k0 in b),dims=','.join(str(k0)for a,k0 in b),possible_copy_gcd=math.gcd(*Counter(b).values())))
 put(A/'direct_components.csv',result);print(cnt)
 print('examples',[(r['id'],r['components'],r['lengths'][:75],r['possible_copy_gcd'])for r in result if r['components']>1][:16])
 tt=read(A/'full_factor.csv');assert len(tt)==sum(math.gcd(int(t['n']),int(t['k']))>1 for t in T)
 for r in tt:
  t=result[int(r['row'])-1];assert r['id']==t['id'] and r['components']==t['lengths']
 s=dict(groups=cnt,full_test=len(tt),possible_copy=sum(r['possible_copy_gcd']>1 for r in result),multiple=sum(x['components']>1 for x in result));dump(V/'direct_components.json',s);print(s)
if __name__=='__main__':run()
