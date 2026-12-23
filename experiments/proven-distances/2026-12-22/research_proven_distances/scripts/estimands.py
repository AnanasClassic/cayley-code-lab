"""Sensitivity to weighting units. Everything here describes the finite archived frame, not new runs."""
from shared import *
from collections import Counter,defaultdict
from itertools import combinations
from fractions import Fraction as Q
from statistics import mean

def run():
 T=read(D/'evidence_status.csv');Z=read(D/'verified_intervals.csv');X=read(D/'outcomes.csv');U={q['row']:q for q in Z};R={r['row']:r for r in T};s=defaultdict(dict);w=defaultdict(Counter);m=['Linear','SUM','Sisyphus'];A1=[];A2=[];A3=[];A4=[];by={}
 for x in X:
  i,t=x['row'],x['seed'];name=x['method'];assert name not in s[i,t];s[i,t][name]=int(x['weight']);w[i][name]+=int(x['weight']);assert x['proved_U']==U[i]['proved_upper']
 for i,r in R.items():
  for a in m:assert abs(float(r[a+'_mean'])-w[i][a]/int(r['starts']))<1e-10
  by[i]={a:Q(w[i][a],int(r['starts']))for a in m}
 def gt(z):return 1 if z>0 else -1 if z<0 else 0
 def summary(c,label):
  cnt=Counter(gt(y[0]) for y in c);return dict(unit=label,count=len(c),first_smaller=cnt[-1],equal=cnt[0],second_smaller=cnt[1],difference_bits=float(mean(a for a,b in c)),difference_pp_n=float(mean(b for a,b in c)*100))
 panel_order=list(dict.fromkeys(r['panel']for r in T));final=[i for i,r in R.items() if r['panel']!='area26'or r['seconds']=='600']
 for which,keys in [('all',list(R)),('longest',final),('A',[i for i in R if R[i]['exact']]),('AB',[i for i in R if R[i]['label']]),('C',[i for i in R if not R[i]['label']])]+[(p,[i for i in R if R[i]['panel']==p])for p in panel_order]:
  sub=set(keys)
  for a,b in combinations(m,2):
   x=[];groups={z:defaultdict(list)for z in ['row','id','space','parent','nk','panel','family']}
   for (i,t),v in s.items():
    if i not in sub:continue
    n=int(R[i]['n']);diff=v[a]-v[b];x.append((diff,Q(diff,n)))
   for i in keys:
    r=R[i];diff=by[i][a]-by[i][b];n=int(r['n'])
    for z,o in groups.items():o[(n,int(r['k']))if z=='nk'else r[z]].append((diff,diff/n))
   for label,c in [('cutoff',x)]+[(z,[(mean(a for a,b in y),mean(b for a,b in y))for y in o.values()])for z,o in groups.items()]:
    A1.append(dict(scope=which,first=a,second=b,**summary(c,label)))
  for method in m:
   for z in ['cutoff','row','parent','space','id','nk','family','panel']:
    wgt=defaultdict(list)
    for i in keys:
     r=R[i];t=int(r['starts']);v=by[i][method];k=[v-int(U[i]['proved_upper']),v-int(U[i]['proved_lower'])];assert min(k)>=0
     val=k+[y/int(r['n'])*100 for y in k];wgt[(r['n'],r['k'])if z=='nk'else r[z]if z!='cutoff'else 0].extend([val]*(t if z=='cutoff'else 1))
    A2.append(dict(scope=which,method=method,unit=z,count=len(wgt)if z!='cutoff'else len(wgt[0]),**{metric:float(mean(mean(y[j]for y in items)for items in wgt.values()))for j,metric in enumerate(['min_mean_excess','max_mean_excess','min_pp_n','max_pp_n'])}))
  if which in ('all','longest','AB','A','C'):
   for key in ['row','id','space','parent','pair','family','panel']:
    gs=defaultdict(set)
    for i in keys:
     r=R[i];gs[(r['n'],r['k'])if key=='pair'else r[key]].add(r['grade'])
    ct=Counter(tuple(sorted(v)) for v in gs.values());A3.append(dict(scope=which,unit=key,units=len(gs),has_A=sum('A2'in k for k in gs.values()),has_AB=sum('A2'in k or 'B1'in k for k in gs.values()),only_A=ct[('A2',)],only_B=ct[('B1',)],only_C=ct[('C1',)],mixed=sum(c for k,c in ct.items()if len(k)>1)))
   for label in ['verified','assume_B']:
    for attribute in ['delta','rate','d']:
     if attribute=='d':continue
     for j in range(10):
      sure=maybe=0
      for i in keys:
       r=R[i];q=U[i];n=int(r['n']);s0=int(r['weight_multiple']);lo=int(q['proved_lower']);hi=int(q['proved_upper']);assert hi%s0==lo%s0==0
       if label=='assume_B' and r['label']:lo=hi=int(r['label'])
       if attribute=='rate':lo=hi=int(r['k'])
       bins={bin10(u,n)for u in range(lo,hi+1,s0)};sure+=bins=={j};maybe+=j in bins
      A4.append(dict(scope=which,assumption=label,attribute=attribute,bin_index=j,rows=len(keys),forced=sure,possible=maybe))
 put(A/'weighting.csv',A1);put(A/'excess_ranges.csv',A2);put(A/'unit_weights.csv',A3);put(A/'identification_bins.csv',A4)
 # Equal parent weight with longest cutoff: average over rows of each transformation, then parents. All multipliers are positive.
 out=[];P={i:R[i]['parent']for i in R};Y=defaultdict(list)
 for x in X:Y[x['row'],x['method']].append(x['outcome'])
 for scope,keys in [('all',list(R)),('longest',final)]:
  for z in ['cutoff','row','id','parent','space','nk','family','panel']:
   for a,b in combinations(m,2):
    gg=Counter();zz={}
    for i in keys:
     r=R[i];zz[i]=i if z=='cutoff'else r[z]if z!='nk'else (r['n'],r['k']);gg[zz[i]]+=1
    mass=sum(int(R[i]['starts'])for i in keys) if z=='cutoff'else len(gg);g=Counter();const=Q(0)
    for i in keys:
     x=Counter(Y[i,a]);y=Counter(Y[i,b]);q=Q(1,mass) if z=='cutoff'else Q(1,mass*gg[zz[i]]*int(R[i]['starts']));const+=(x['yes']-y['yes'])*q;g[P[i]]+=(x['unknown']-y['unknown'])*q
    low=const+sum(min(j,0)for j in g.values());high=const+sum(max(j,0)for j in g.values());out.append(dict(scope=scope,unit=z,first=a,second=b,n=mass,groups_matter=sum(bool(v)for v in g.values()),low_pp=float(100*low),high_pp=float(100*high)))
 put(A/'weighted_hit_bounds.csv',out)
 for v in A1[:8]:print(v)
 print('excluded:',Counter(q['control_distance_excluded'] for q in Z))
if __name__=='__main__':run()
