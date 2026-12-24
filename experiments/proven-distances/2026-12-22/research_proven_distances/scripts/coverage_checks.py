"""Independent cross-check on target lengths. No inputs from coverage.py except its published outputs for comparison."""
from shared import read,put,A,D
from collections import Counter,defaultdict
r=read(D/'evidence_status.csv');cat=read(D/'catalog_final.csv');db=read(D/'duplichan_parameters.csv');strict=read(D/'strict_examples.csv')
key=lambda r:(int(r['n']),int(r['k']))
T=Counter(map(key,r)); P=Counter(p for _,p in set((x['panel'],key(x))for x in r));N=set(i for i,j in T);C=set(map(key,cat));Z=set(key(x)for x in cat if x['role']!='word only');M=set(key(x)for x in cat if x['role']=='Magma completed');QA=set(key(x)for x in cat if x['final']=='A2');S=set(map(key,strict));db1,db2=[set(key(x) for x in db if x['source']==j)for j in ('D102','D20')];assert len(C)==150 and len(Z)==140
ref={r['scenario']:r for r in read(A/'coverage.csv')};pairs={key(r):r for r in read(A/'coverage_by_pair.csv')};results=[];supported={}
for name,base in [('C',Z),('C150',C),('Magma',M),('D102',db1),('CD102',db1|Z),('C150D102',db1|C),('MD102',db1|M),('D20',db2),('CD20',db2|Z),('C150D20',db2|C),('MD20',db2|M),('S',S),('C_A',QA),('CS',QA|S)]:
 for mode in ('all','both k>1 and k<n'):
  if mode!='all'and name not in ('S','CD102','CD20'):continue
  rows=defaultdict(set)
  for n,k in base:
   if mode=='all'or 1<k<n:rows[n].add(k)
  answers={op:set()for op in ('direct','tensor','sum','plotkin')};answers['direct']=T.keys()&base if mode=='all' else {p for p in T if p in base and 1<p[1]<p[0]}
  for m in rows:
   for n in rows:
    if n*m in N and m>=2 and n>=2:
     for i in rows[m]:
      for j in rows[n]:
       if (m*n,i*j) in T:answers['tensor'].add((m*n,i*j))
    if m+n in N:
     # coefficient >0 at position k iff k occurs in the Minkowski sum
     b=sum(1<<j for j in rows[n]);res=0
     for i in rows[m]:res|=b<<i
     for p in T:
      if p[0]==m+n and (res>>p[1])&1:
       answers['sum'].add(p)
       if n==m:answers['plotkin'].add(p)
  answers['tensor_direct']=answers['direct']|answers['tensor']; answers['four']=set().union(*answers.values())
  for op,q in answers.items():
   tt=name+'_'+op;row=dict(source=name,source_pairs=sum(map(len,rows.values())),component_rule=mode,operation=op,nk=len(q),pnk=sum(P[p]for p in q),rows=sum(T[p]for p in q))
   if mode=='all' and tt in ref:
    assert all(int(pairs[p][tt])==(p in q)for p in T),tt
    assert [row[v]for v in ('nk','pnk','rows')]==[int(ref[tt][v]) for v in ('exact_nk','exact_panel_nk','rows_at_nk')],tt
   if mode=='all':supported[tt]=q
   results.append(row)
put(A/'coverage_checks.csv',results)
# sharp support constraints on product; independent iteration over n1 and k1
for p in T:
 n,k=p
 for rule,valid in [('arithmetic',lambda i,j:True),('proper',lambda i,j:i>j),('both_k2_proper',lambda i,j:i>j>1),('necessary_d3',lambda i,j:(1<<(i-j))>=i+1)]:
  ex=any(valid(a,u)and valid(n//a,k//u)for a in range(2,n)if n%a==0 for u in range(1,min(k,a)+1)if k%u==0 and k//u<=n//a)
  assert ex==bool(int(pairs[p]['limit_'+rule])),(p,rule)
for v in results:
 if v['operation']in ('tensor','tensor_direct','four'):print(*v.values())
print('C150 vs C',[(name,supported['C150'+name]-supported['C'+name])for name in ('_tensor','D102_tensor_direct','D20_tensor_direct')])
