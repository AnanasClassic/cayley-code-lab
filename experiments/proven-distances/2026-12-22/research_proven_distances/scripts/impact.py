"""Audit all independent finite upper bounds and their sensitivity, with one common d per parent."""
from shared import *
from collections import Counter, defaultdict
from itertools import combinations
from fractions import Fraction

def verify_bound(b):
 # Audit with integer Krawtchouk evaluation from (1-z)^t*(1+z)^(n-t); at half-integer t use 2^j times coefficient.
 n,k,r,d,m=[int(b[a])for a in ['n','k','r','Navon','minor']];assert 0<=r<n and 1<=m<=1+r and 2*k>1 and 2*n<(1<<k)
 size=sum(math.comb(n,i)for i in range(1+r));assert size==int(b['vol'])and size*n<1<<k
 # Determinant at j=m equals m! K_m(t), with t=d+1-1/2. Evaluate from the generalized binomial sum.
 a=[1];c=[1];t=2*d+1
 for j in range(1,m+1):
  a.append(a[-1]*(t-2*j+2));c.append(c[-1]*(2*n-t-2*j+2))
 p=sum((-1)**j*math.comb(m,j)*a[j]*c[m-j]for j in range(m+1));assert p<=0
 q=int(b['Griesmer'])+1;assert sum((q+(1<<i)-1)//(1<<i)for i in range(k))>n
 assert sum(math.comb(n,i)for i in range(1+int(b['Hamming'])//2))>1<<(n-k)
 assert int(b['best'])==min(int(b['Griesmer']),int(b['Hamming']),int(b['Navon']),n-k+1)
 return dict(n=n,k=k,r=r,vol=size,upper=d,minor=m,det_sign=-int(p<0),scaled_abs_bits=abs(p).bit_length())

def run():
 P=read(A/'finite_limits.csv');tests=[verify_bound(r) for r in P];put(V/'independent_minors.csv',tests)
 T=read(D/'evidence_status.csv');Z=read(A/'universal_check.csv');R={r['row']:r for r in T};U={r['row']:r for r in Z};B={r['parent']:U[r['row']]for r in T};G=defaultdict(list);O=defaultdict(dict);methods=['Linear','SUM','Sisyphus'];refined=[]
 for w in read(D/'upper_witnesses.csv')+read(D/'other_witnesses.csv'):
  name=w.get('method','Linear');k=(w['row'],w['seed']);assert name not in O[k];O[k][name]=int(w['weight'])
 for r in T:
  p=r['parent'];b=U[r['row']];assert r['id']==b['id'] and B[p]['final_U']==b['final_U'];g=int(r['weight_multiple']);uf=(int(b['final_U'])//g)*g
  assert int(r['lower'])<=uf and (int(r['lower'])==uf)==bool(r['exact']);assert not r['label'] or int(r['label'])<=uf;assert uf==int(b['final_U']);G[p].append(r)
  refined.append(dict(row=r['row'],panel=r['panel'],id=r['id'],parent=p,sha256=r['sha256'],n=r['n'],k=r['k'],grade=r['grade'],exact=r['exact'],source_claim=r['source_claim'],weight_multiple=g,proved_lower=r['lower'],word_upper_three=r['upper'],word_upper_expanded=b['archive_U'],universal_upper=b['upper_global'],proved_upper=uf,delta_L=int(r['lower'])/int(r['n']),delta_U=uf/int(r['n']),control_d=r['control_d'],control_distance_excluded=int(uf<int(r['control_d'])or int(r['control_d_excluded']))))
 put(D/'verified_intervals.csv',refined);sc={};cens=[];su=[];sens=[];keygroups=[];imp=[];assert len(O)==2241
 for scope in ['all_cutoffs','longest','shortest']+sorted(set(r['panel']for r in T)):
  keep={i for i,r in R.items() if scope=='all_cutoffs' or scope==r['panel'] or scope in ('shortest','longest')and (r['panel']!='area26'or int(r['seconds'])==(600 if scope=='longest' else 120))}
  trials=defaultdict(list)
  for (i,s),w in O.items():
   if i in keep:assert len(w)==3;trials[R[i]['parent']].append((i,s,w))
  for scenario in ['three','archive','finite','all']:
   uni=lambda p:dict(three=int(G[p][0]['upper']),archive=int(B[p]['archive_U']),finite=min(int(B[p]['upper_global']),int(G[p][0]['upper'])),all=int(B[p]['final_U']))[scenario]
   for m in methods:
    vals=Counter();assumeB=0
    for p,runs in trials.items():
     u=uni(p);E=G[p][0]['exact'];d=G[p][0]['label']
     for i,s,w in runs:
      t=w[m];assert u<=t
      if E:assert u==int(E)
      if d and t==int(d):assumeB+=1
      v='no' if t>u else 'yes' if E else 'unknown';vals[v]+=1
      if scenario=='all' and scope=='all_cutoffs':cens.append(dict(row=i,id=R[i]['id'],seed=s,method=m,weight=t,proved_U=u,outcome=v))
    n=sum(vals.values());su.append(dict(scope=scope,sources=scenario,method=m,rows=len(keep),parents=len(trials),cutoffs=n,yes=vals['yes'],no=vals['no'],unknown=vals['unknown'],hit_low=vals['yes'],hit_high=n-vals['no'],low_if_trust_B=assumeB))
   for a,b in combinations(methods,2):
    lo=0;hi=0;known=0;impn=0;macro_min=Fraction(0);macro_max=Fraction(0)
    for p,runs in trials.items():
     u=uni(p);E=G[p][0]['exact'];c={m:sum(w[m]==u for i,s,w in runs)for m in methods};delta=c[a]-c[b];l=h=delta
     if not E:
      l=min(delta,0);h=max(delta,0);impn+=int(delta!=0)
      if scenario=='all' and delta and scope in ['all_cutoffs','longest']:
       r=G[p][0];imp.append(dict(scope=scope,method_1=a,method_2=b,parent=p,n=r['n'],k=r['k'],family=r['family'],panel=';'.join(sorted(set(R[i]['panel']for i,s,w in runs))),starts=len(runs),L=r['lower'],U=u,status=r['grade'],first_at_U=c[a],second_at_U=c[b],delta_if_d_U=delta,delta_if_d_lower=0))
     else:known+=delta
     lo+=l;hi+=h;macro_min+=Fraction(l,len(runs));macro_max+=Fraction(h,len(runs))
    sens.append(dict(scope=scope,sources=scenario,method_1=a,method_2=b,parents=len(trials),trials=n,exact_delta=known,affecting=impn,low=lo,high=hi,low_rate=lo/n,high_rate=hi/n,macro_parent_low=float(macro_min/len(trials)),macro_parent_high=float(macro_max/len(trials))))
 put(A/'impact_summary.csv',su);put(A/'impact_differences.csv',sens);put(A/'decisive_groups.csv',imp);put(D/'outcomes.csv',sorted(cens,key=lambda x:(int(x['row']),int(x['seed']),x['method'])));
 print(su[9:12],sens[9],sens[21]);q=Counter(x['control_distance_excluded'] for x in refined);l=Counter(r['family']for r in imp if r['scope']=='all_cutoffs' and r['method_1']=='Linear'and r['method_2']=='SUM');print('families',l,'exclusions',q)
if __name__=='__main__':run()
