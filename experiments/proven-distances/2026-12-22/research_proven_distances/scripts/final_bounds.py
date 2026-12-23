"""Pure tabular post-pass: attach extra lower bounds and check the estimands from individual outcomes.
This is intentionally downstream of the pre-fixed analyses; no access to the project tree or archives.
"""
from shared import *
from collections import defaultdict, Counter
from fractions import Fraction

def run():
 assert __debug__
 B={r['row']:r for r in read(D/'evidence_status.csv')}; Z=read(D/'verified_intervals.csv');X={r['row']:r for r in read(A/'plotkin_exclusions.csv') if r['two_correctable_extra']=='1'}
 assert len(B)==len(Z)==671 and len(X)==15
 amended=[];groups=defaultdict(list); byid=defaultdict(list); changed=set(); status=Counter(); outcomes=read(D/'outcomes.csv');runby=defaultdict(dict)
 for r in Z:
  i=r['row'];t=B[i];v=int(r['weight_multiple']);l0=int(r['proved_lower']);n=int(r['n']);s=(max(5,l0)+v-1)//v*v if i in X else l0;u=int(r['proved_upper']);d=int(r['control_d'])
  assert all(t[x]==r[x]for x in 'id panel sha256 parent grade n k exact'.split());assert v>0 and s%v==u%v==0 and l0<=s<=u
  if i in X:assert X[i]['id']==r['id'] and s>l0;changed.add(r['parent'])
  assert int(d<s or d>u or d%v!=0)==int(r['control_distance_excluded'])
  assert (s==u)==(t['grade']=='A2')==bool(t['exact']) and 10*s//n==10*l0//n
  if t['label']:assert s<=int(t['label'])<=u and int(t['label'])%v==0
  if t['exact']:assert s==int(t['exact'])
  item={k:r[k]for k in 'row panel id parent sha256 n k grade exact source_claim weight_multiple'.split()};item.update(seconds=t['seconds'],family=t['family'],starts=t['starts'],base_lower=l0,additional_check='unique_0_1_2_syndromes' if s!=l0 else '',proved_lower=s,proved_upper=u,delta_L=s/n,delta_U=u/n)
  for key in ('word_upper_three','word_upper_expanded','universal_upper','control_d','control_distance_excluded'): item[key]=r[key]
  amended.append(item);groups[r['parent']].append(item);byid[r['id']].append(item)
 assert len(groups)==479 and len(byid)==611 and len(changed)==9
 assert all(len({(v['proved_lower'],v['proved_upper'],v['weight_multiple'])for v in g})==1 for g in groups.values())
 last={max(g,key=lambda r:int(r['seconds']))['row'] for g in byid.values()};assert len(last)==611
 for e in outcomes:
  r=amended[int(e['row'])-1];assert r['id']==e['id']and r['row']==e['row'];w=int(e['weight']);u=r['proved_upper'];assert u<=w<=int(r['n'])and w%int(r['weight_multiple'])==0
  a='no' if w>u else 'yes'if u==r['proved_lower']else 'unknown';assert e['outcome']==a;status[a]+=1
  st=runby[e['row'],e['seed']];assert e['method']not in st;st[e['method']]=w
 assert len(runby)==2241 and all(len(g)==3 for g in runby.values())
 for scope in ('all_cutoffs','longest'):
  data=defaultdict(list);n=0
  for (i,s),st in runby.items():
   if scope=='longest' and i not in last:continue
   n+=1;data[B[i]['parent']].append(st)
  assert len(data)==479
  for e in read(A/'impact_summary.csv'):
   if e['scope']!=scope or e['sources']!='all':continue
   c=Counter()
   for p,z in data.items():
    g=groups[p][0];u=g['proved_upper'];l=g['proved_lower']
    for t in z:c['no'if t[e['method']]>u else 'yes'if l==u else 'unknown']+=1
   assert n==int(e['cutoffs'])and all(c[x]==int(e[x])for x in ('yes','no','unknown'))
  for e in read(A/'impact_differences.csv'):
   if e['scope']!=scope or e['sources']!='all':continue
   a=e['method_1'];b=e['method_2'];low=high=aff=0;al=ah=Fraction(0);needed=[]
   for p,z in data.items():
    g=groups[p][0];u=g['proved_upper'];l=g['proved_lower'];v=int(g['weight_multiple']);ca=Counter(t[a] for t in z);cb=Counter(t[b] for t in z)
    # Explicitly evaluate all integer distances compatible with the endpoints and divisibility.
    deltas={ca[d]-cb[d]for d in range(l,u+1,v)};low+=min(deltas);high+=max(deltas);al+=Fraction(min(deltas),len(z));ah+=Fraction(max(deltas),len(z));aff+=len(deltas)>1
    if scope=='longest'and (a,b)==('Linear','SUM')and len(deltas)>1:
     assert len(groups[p])==1 and p not in changed and not g['exact'] and g['row']in last
     needed.append({k:g[k]for k in 'row parent panel id sha256 n k family seconds starts proved_lower proved_upper weight_multiple'.split()}|dict(Linear_at_U=ca[u],SUM_at_U=cb[u],difference_if_exact_at_U=ca[u]-cb[u],difference_if_strictly_less=0))
   assert (low,high,aff)==tuple(int(e[x])for x in ('low','high','affecting'))
   for x,j in ((al,'low'),(ah,'high')):assert abs(float(x/479)-float(e['macro_parent_'+j]))<1e-14
   if needed:
    assert len(needed)==15 and Counter(r['difference_if_exact_at_U']for r in needed)=={-1:13,1:2}
    assert {g['parent']for g in needed}=={r['parent'] for r in read(A/'decisive_groups.csv') if (r['scope'],r['method_1'],r['method_2'])==(scope,a,b)}
    put(A/'next_15.csv',sorted(needed,key=lambda r:int(r['row'])))
 put(D/'final_intervals.csv',amended)
 res=dict(rows=len(amended),improved_lower=len(X),improved_lower_parents=len(changed),exact=sum(bool(r['exact'])for r in amended),min_for_delta_lt_01=sum(10*r['proved_upper']<int(r['n'])for r in amended),max_for_delta_lt_01=sum(10*r['proved_lower']<int(r['n'])for r in amended),outcomes_rechecked=status,unchanged_control_exclusions=sum(int(r['control_distance_excluded'])for r in amended),all_and_longest_estimands='all three method pairs; intervals and macro limits verified by enumeration of admissible d')
 print(res);dump(V/'final_bounds.json',res)
if __name__=='__main__':run()
