"""Descriptive tables and conservative bounds on outcomes; no sampling inference."""
from shared import *
from coverage import nk
from collections import Counter,defaultdict
from itertools import combinations
from fractions import Fraction
import statistics as stat
METHODS=['Linear','SUM','Sisyphus']
def group(rs,f):
 c=defaultdict(list)
 for r in rs:c[f(r)].append(r)
 return dict(c)

def sample(items):
 return dict(rows=len(items),unique_id=len({r['id']for r in items}),raw=len({r['sha256']for r in items}),subspaces=len({r['space']for r in items}),parents=len({r['parent']for r in items}),families=len({r['family']for r in items}),n_counts=len({r['n']for r in items}),nk=len({nk(r)for r in items}),nkd_labeled=len({(*nk(r),r['label'])for r in items if r['label']}),A_rows=sum(bool(r['exact'])for r in items),A_pairs=len({nk(r)for r in items if r['exact']}),A_parents=len({r['parent']for r in items if r['exact']}),B_rows=sum(r['grade']=='B1'for r in items),C_rows=sum(r['grade']=='C1'for r in items),AB_pairs=len({nk(r)for r in items if r['label']}),linked_publication=sum(bool(r['source'])for r in items),linked_parents=len({r['parent']for r in items if r['source']}),budgets=';'.join(str(s)+'s*'+str(t)for s,t in sorted({(int(r['seconds']),int(r['starts']))for r in items})),cutoffs=sum(int(r['starts'])for r in items),n_min=min(int(r['n'])for r in items),n_max=max(int(r['n'])for r in items))

def match_stats(R):
 cnt=Counter();g=group(R,lambda x:x['parent']);ids=group(R,lambda x:x['id']);cs=group(R,lambda r:r['space']);assert all(len({r['parent'] for r in y})==1 for y in cs.values());assert all(len({r['space'] for r in y})==1 for y in ids.values());assert all(len({(r['label'],r['upper'],r['grade'],r['family'])for r in y})==1 for y in g.values())
 raw=read(D/'benchmark.csv');units=[];q={'all':R,'A':[r for r in R if r['exact']],'B':[r for r in R if r['grade']=='B1'],'AB':[r for r in R if r['label']],'C':[r for r in R if r['grade']=='C1'],'matched_D102':[r for r in R if r['source']]}
 for typ,groups in [('total',q),('panel',group(R,lambda r:r['panel'])),('family',group(R,lambda r:r['family'])),('pair',group(R,lambda r:nk(r))),('panel_x_time',group(R,lambda r:r['panel']+'_'+r['seconds']))]:
  for key,rs in groups.items():units.append(dict(unit=typ,name=key if typ!='pair'else ('%s_%s'%key),**sample(rs)))
 put(A/'strata.csv',units)
 el=[]
 for name,xx in [('panel',group(R,lambda r:r['panel'])),('family',group(R,lambda r:r['family']))]:
  for k,rs in xx.items():
   t=[int(raw[int(r['row'])-1]['rows_H'])-(int(r['n'])-int(r['k']))for r in rs];ps=[float(r['density'])for r in rs];el.append(dict(unit=name,key=k,rows=len(rs),density_min=min(ps),density_median=stat.median(ps),density_max=max(ps),dependent_checks=sum(i>0 for i in t),median_redundant_checks=stat.median(t),max_redundant_checks=max(t),zero_parity_all=sum(r['contains_odd']=='0'for r in rs),A_exact=sum(bool(r['exact'])for r in rs)))
 put(A/'structure_by_stratum.csv',el)
 # Matched changes in d can be asserted only if exact, or bracket separates. No transfer from elsewhere.
 methods=METHODS;by=['A','B','AB','C','all'];ev=[];change=[];comp=[]
 for a in by:
  x=q[a];s=sum(int(r['starts'])for r in x);com=Counter();b=[r for r in x if r['label']];orig=[int(r['label'])-int(r['control_d'])for r in b];n=len(b)
  change.append(dict(stratum=a,total=len(x),old_label=n,d_match=sum(y==0 for y in orig),control_d_strictly_less_by_label=sum(y>0 for y in orig),control_d_strictly_more_by_label=sum(y<0 for y in orig),median_label_d=stat.median(int(r['label'])for r in b) if b else '',median_control_d_matched=stat.median(int(r['control_d'])for r in b)if b else '',median_abs_delta_change=stat.median(abs(u)/int(r['n'])for r,u in zip(b,orig))if b else '',bin_delta_match=sum(bin10(int(r['label']),nk(r)[0])==bin10(int(r['control_d']),nk(r)[0])for r in b),strictly_larger_control_d=sum(int(r['control_d'])>int(r['upper'])for r in x),strictly_smaller_control_d=sum(int(r['control_d'])<int(r['lower'])for r in x),d_inequality_certified=sum(int(r['control_d_excluded'])for r in x),provably_odd=sum(int(r['contains_odd'])for r in x)))
  for w in methods:
   eq=sum(int(r[w+'_label_hits'])for r in b);near=sum(int(r[w+'_label_hits'])>0 for r in b);sure=sum(int(r[w+'_label_hits'])for r in x if r['exact']);miss=sum(int(r[w+'_better_word_known'])for r in x);mis_if_B=sum(int(r['starts'])-int(r[w+'_label_hits'])for r in b);unc=s-sure-miss;perfect=sum(int(r[w+'_label_hits'])==int(r['starts'])for r in b);assert unc>=0
   ev.append(dict(unit='cutoffs',stratum=a,method=w,rows=len(x),trials=s,trials_with_label=sum(int(r['starts'])for r in b),equals_label=eq,rows_any_hit=near,rows_all_hit=perfect,definite_yes=sure,definite_no=miss,uncertain=unc,min_true=sure,max_true=s-miss,conditional_min_if_B=eq,conditional_max_if_B=s-miss-sum((int(r['starts'])-int(r[w+'_label_hits']))-int(r[w+'_better_word_known'])for r in b)))
  for m,u in combinations(methods,2):
   outcome=Counter();fixed=0;contrib=defaultdict(int);deltas=[];closed=0
   for r in x:
    l=int(r[m+'_better_word_known']);j=int(r[u+'_better_word_known']);t=int(r['starts']);diff=j-l;hi=float(r[m+'_mean'])-float(r[u+'_mean']);deltas.append(hi);outcome['same'if hi==0 else 'first_smaller'if hi<0 else 'second_smaller']+=1
    if r['exact']:fixed+=diff
    elif int(r['lower'])<int(r['upper']):contrib[r['parent']]+=diff
    if r['label']:closed+=int(r[m+'_label_hits'])-int(r[u+'_label_hits'])
   # For any unlabelled parent p, d=U => difference b_p. d<U => both have zero exact hits.
   low=fixed+sum(min(z,0)for z in contrib.values());high=fixed+sum(max(z,0)for z in contrib.values());assert low<=high
   comp.append(dict(stratum=a,first=m,second=u,total_rows=len(x),first_smaller=outcome['first_smaller'],same_weight=outcome['same'],second_smaller=outcome['second_smaller'],mean_raw_first_minus_second=stat.mean(deltas),trials_each=s,verified_hit_difference=fixed,if_trust_labels_labeled_only=closed,bound_hit_diff_low=low,bound_hit_diff_high=high,share_low=low/s,share_high=high/s))
 put(A/'comparison_bounds.csv',comp);put(A/'control_shifts.csv',change)
 # Remove double use of trajectories. Keep longest observed budget per instance as a sensitivity.
 last=[max(v,key=lambda r:int(r['seconds']))for v in ids.values()];L=q['all'];nrows={}
 for a,y in [('longest_cut_per_id',last),*[(t,z)for t,z in group(R,lambda r:r['panel']+'_'+r['seconds']).items()]]:
  for w in methods:
   x=[r for r in y if r['label']];v=sum(int(r['starts'])for r in y);u=sum(int(r[w+'_label_hits'])for r in x if r['exact']);f=sum(int(r[w+'_better_word_known'])for r in y);e=sum(int(r[w+'_label_hits'])for r in x);lt=sum(int(r['starts'])for r in x)
   ev.append(dict(unit='sensitivity',stratum=a,method=w,rows=len(y),trials=v,trials_with_label=lt,equals_label=e,rows_any_hit=sum(int(r[w+'_label_hits'])>0 for r in x),rows_all_hit=sum(int(r[w+'_label_hits'])==int(r['starts'])for r in x),definite_yes=u,definite_no=f,uncertain=v-u-f,min_true=u,max_true=v-f,conditional_min_if_B=e,conditional_max_if_B=v-f-sum((int(r['starts'])-int(r[w+'_label_hits']))-int(r[w+'_better_word_known'])for r in x)))
 put(A/'success_bounds.csv',ev)
 # Macro-averages: one vote per row or per known parent, not an inference on unseen codes.
 mac=[]
 for k in by:
  for w in methods:
   for unit,idx in [('row','row'),('parent','parent'),('space','space'),('id','id')]:
    z=group(q[k],lambda r:r[idx]);per=[]
    for key,rs in z.items():
     yes=stat.mean((int(r[w+'_label_hits'])/int(r['starts'])if r['exact']else 0)for r in rs);mx=1-stat.mean(int(r[w+'_better_word_known'])/int(r['starts'])for r in rs);ab=stat.mean(int(r[w+'_label_hits'])/int(r['starts'])for r in rs)if all(r['label']for r in rs)else None;per.append((yes,mx,ab))
    mac.append(dict(stratum=k,method=w,unit=unit,unit_count=len(z),min_hit=stat.mean(x[0]for x in per),max_hit=stat.mean(x[1]for x in per),mean_vs_B=stat.mean(x[2]for x in per)if all(x[2]is not None for x in per)else''))
 put(A/'macro_rates.csv',mac)
 # Correlated groups and cross-panel/manifest overlaps
 proj=read(D/'v1_final.csv');multi=[]
 for k,x in g.items():
  if len(x)==1:continue
  multi.append(dict(parent=k,rows=len(x),panels=';'.join(sorted({r['panel']for r in x})),ids=len({r['id']for r in x}),sha=len({r['sha256']for r in x}),spaces=len({r['space']for r in x}),A=bool(x[0]['exact']),name_list=';'.join(sorted({r['id']for r in x}))))
 put(A/'lineages.csv',multi)
 v1=[]
 for p,items in group(proj,lambda x:x['panel']).items():
  t={r['space']for r in items if r['space']};v1.append(dict(panel=p,rows=len(items),pairs=len(set(nk(i)for i in items)),open=sum(int(r['in_open_zip'])for r in items),stated_exact=sum(r['legacy_type']=='exact'for r in items),audited_A=sum(r['audited']=='A2'for r in items),linked_frame_frozen=sum(r['space'] in t for r in R)if t else '',linked_by_parent=sum(any(w['space']in t for w in g[r['parent']])for r in R)if t else '',unique_spaces=len(t)if t else '',audited_statuses=json.dumps(dict(Counter(i['audited']for i in items)),sort_keys=True)))
 put(A/'older_panels.csv',v1)
 print('units',units[:3]);print('obs',change);

def quant(hist,t):
 # inverse empirical CDF: first value with F(x)>=t, t=0 means min
 total=sum(hist.values());idx=max(1,math.ceil(t*total));s=0
 for x in sorted(hist):
  s+=hist[x]
  if s>=idx:return x
 raise ValueError(total)

def numeric(F):
 new=read(D/'controls.csv');cat=read(D/'catalog_final.csv');pub=read(D/'duplichan_parameters.csv');strict=read(D/'strict_database.csv');R=[];freq=[];raw=[];spec=[];src={};groups={};summ=[]
 def add(name,n,k,d,c=1,rho=None):
  if c==0:return
  if name not in src:src[name]=defaultdict(Counter)
  for key,v in [('n',n),('k',k),('n-k',n-k),('R',Fraction(k,n)),('d',d),('delta',Fraction(d,n)if d else None),('density_H',rho)]:
   if v is not None:src[name][key][v]+=c
 for x in F:
  n,k=nk(x);d=int(x['label'])if x['label']else None;rho=float(x['density']);add('frame',n,k,d,1,rho);add('frame_'+x['grade'],n,k,d,1,rho);add('panel:'+x['panel'],n,k,d,1,rho);add('control_row_weighted',n,k,int(x['control_d']));
  if d:add('frame_AB',n,k,d,1,rho);add('control_on_AB',n,k,int(x['control_d']))
  if x['exact']:add('control_on_A',n,k,int(x['control_d']))
 for p in ('id','parent','space'):
  for v in group(F,lambda t:t[p]).values():
   x=v[0];add('frame_'+p,*nk(x),int(x['label'])if x['label']else None)
 for x in new:add('control_pair_weighted',*nk(x),int(x['d']));add('frame_pair',*nk(x),None)
 for x in cat:
  d=int(x['declared'])if x['role']!='word only'else None;add('C150',*nk(x),d)
  if d:add('C140',*nk(x),d)
  if x['final']=='A2':add('C_A',*nk(x),d)
 for x in pub:add(x['source'],*nk(x),int(x['d_reported']),int(x['rows']))
 for x in strict:add('S',*nk(x),int(x['d']),int(x['verified']))
 for x in read(D/'additional_collections.csv'):
  if int(x['rank'])!=int(x['k']):continue
  add(x['collection']+':rank_ok',*nk(x),int(x['d_in_file'])if x['d_in_file'] else None)
 for x in read(D/'v1_final.csv'):
  if x['panel']=='SEALED':continue
  add('v1:'+x['panel'],*nk(x),int(x['target'])if x['target']and x['legacy_type']=='exact'else None)
 for key,v in src.items():
  for m,h in v.items():
   if not h:continue
   n=sum(h.values());total=sum(v['n'].values());a=[float(quant(h,t/100))for t in [0,10,25,50,75,90,100]];R.append(dict(source=key,metric=m,total=total,N=n,missing=total-n,mean=sum(float(t)*c for t,c in h.items())/n,minimum=a[0],p10=a[1],q25=a[2],median=a[3],q75=a[4],p90=a[5],maximum=a[6]))
   if m in ['R','delta','density_H']:
    bins=Counter()
    for z,c in h.items():bins[min(9,int(z*10))]+=c
    for j in range(10):freq.append(dict(source=key,metric=m,bin_index=j,from_inclusive=j/10,to=(j+1)/10,inclusive_end=int(j==9),N=n,count=bins[j],share=bins[j]/n,missing=total-n))
   else:
    for k,c in sorted(h.items()):raw.append(dict(source=key,metric=m,value=k,count=c,N=n,missing=total-n))
 put(A/'distributions.csv',R);put(A/'bins.csv',freq);put(A/'marginals.csv',raw)
 # Sharp for rectangular constraints per observation, not necessarily attainable by codes.
 for mode in ['strict','assume_B']:
  for j in range(10):
   always=maybe=0
   for r in F:
    d=int(r['label']) if mode=='assume_B'and r['label']else None;f=d or int(r['lower']);g=d or int(r['upper']);q=int(r['weight_multiple']);assert not f%q and not g%q
    b={bin10(u,int(r['n'])) for u in range(f,g+1,q)};always+=b=={j};maybe+=j in b
   spec.append(dict(mode=mode,bin_index=j,N=len(F),forced=always,possible_upper=maybe))
 put(A/'delta_censoring.csv',spec)
 # Marginal composition distances by TV; distributions over stated units, no significance test.
 for a,b in [('frame','D20'),('frame','D102'),('frame','S'),('frame','C140'),('frame','frame_A2'),('frame','frame_AB'),('frame','control_pair_weighted'),('frame','control_row_weighted'),('frame_pair','control_pair_weighted'),('frame_A2','control_on_A'),('frame_AB','control_on_AB'),('frame_AB','D102'),('frame_AB','D20'),('frame_AB','S'),('frame_A2','S'),('D20','S')]:
  for key in ('n','k','n-k','R','d','delta'):
   x=src[a][key];y=src[b][key];N=sum(x.values());M=sum(y.values());
   if not N*M:continue
   if a=='frame'and key in ('d','delta'):continue
   if key in ['R','delta']:
    def binned(h):
     k=Counter()
     for v,t in h.items():k[min(9,int(v*10))]+=t
     return k
    x=binned(x);y=binned(y)
   tv=sum(abs(x[j]/N-y[j]/M)for j in x.keys()|y.keys())/2
   summ.append(dict(left=a,right=b,measure=key,N=N,M=M,bin='0.1'if key in ('R','delta')else 'exact integer',total_variation=tv))
 put(A/'distribution_shift.csv',summ)

def tensor_checks(f):
 examples=read(A/'construction_examples.csv');matches=[];by=group(examples,lambda x:(x['scenario'],x['op']));dists=[]
 for (g,x),z in by.items():
  ps={nk(a):a for a in z};sel=[a for a in f if nk(a) in ps];top=[int(r['max_d'])for r in z];nz=len(z)
  dists.append(dict(source=g,op=x,pairs=nz,rows=len(sel),min_of_max=min(top),max_of_max=max(top),median_of_max=stat.median(top),at_most4=sum(j<=4 for j in top),at_most8=sum(j<=8 for j in top),max_d_over_n_median=stat.median(int(r['max_d'])/int(r['n'])for r in z),all_d_excluded_by_interval=sum(all(not int(a['lower'])<=int(d)<=int(a['upper']) or int(d)%int(a['weight_multiple'])for d in ps[nk(a)]['available_d'].split())for a in sel),matches_known_label=sum(bool(a['label'])and a['label']in ps[nk(a)]['available_d'].split()for a in sel)))
  for a in sel:
   if a['label']and a['label']in ps[nk(a)]['available_d'].split():matches.append(dict(source=g,op=x,row=a['row'],id=a['id'],n=a['n'],k=a['k'],d_label=a['label'],grade=a['grade'],family=a['family']))
 put(A/'triple_matches.csv',matches);put(A/'construction_shifts.csv',dists)
if __name__=='__main__':
 F=read(D/'evidence_status.csv');match_stats(F);numeric(F);tensor_checks(F)
