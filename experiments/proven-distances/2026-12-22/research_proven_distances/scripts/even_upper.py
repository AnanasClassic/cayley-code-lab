"""Verify the finite implication in D2, Prop. on even lengths. Uses reported odd maxima only."""
from shared import *
D0=collections.defaultdict(dict);cnt=collections.Counter();above=collections.Counter();H={(int(x['n']),int(x['k'])):int(x['L'])for x in read(D/'grassl_snapshot.csv')};C={(int(x['n']),int(x['k'])):x for x in read(A/'orbit_audit.csv')};L0=collections.Counter(); full=collections.Counter()
for row in read(D/'duplichan_parameters.csv'):
 if row['source']!='D20':continue
 n,k,d,v=map(int,[row[key]for key in ['n','k','d_reported','rows']]); D0[n][k]=max(d,D0[n].get(k,0));cnt[n,k]+=v
 if n<=256:
  if n not in [252,254,255]:full['total']+=v;full['equals']+=v*(d==H[n,k]);assert d<=H[n,k]
  if d>H[n,k]:above[n,k]+=v
  if n%2 and 7<=n<=253 and 2<=k<=n-2:L0[n,k]+=v
rows=[];eqs=0
for n in range(2,257,2):
 h=n&(-n);m=n//h; B=dict(D0[m]); assert all(C[m,k]['complete']=='1' for k in B);B.update({0:9999,m:1}); old={(0,0):9999}
 # Each state is (sum of dimensions, last dimension); only the largest min matters.
 for i in range(h):
  nxt=collections.defaultdict(int)
  for (s,j),v in old.items():
   for k,d in B.items():
    if k>=j: nxt[s+k,k]=max(nxt[s+k,k],min(v,(1<<i.bit_count())*d))
  old=nxt
 out=collections.defaultdict(int)
 for (s,j),u in old.items():out[s]=max(out[s],u)
 for k in range(1,n):
  obs=D0[n].get(k,0);b=out[k];assert obs<=b<=H[n,k],(n,k,obs,b,H[n,k]);eqs+=int(b==H[n,k]);rows.append(dict(n=n,k=k,odd_core=m,available_rows=cnt[n,k],largest_listed=obs or '',relaxed_max_if_odd_labels_correct=b or '',grassl_20261129=H[n,k],possible_dimension=int(b>0)))
put(A/'even_upper.csv',rows);r=dict(grid=len(rows),possible_relaxed=sum(r['possible_dimension']for r in rows),equal=eqs,over=0,threshold255_above_cells=len(above),threshold255_above_rows=sum(above.values()),other_lengths=full,odd_7_to_253_cells=len(L0),odd_7_to_253_rows=sum(L0.values()));assert {n for n,k in above}=={255};print(r);dump(V/'even_upper.json',r)
