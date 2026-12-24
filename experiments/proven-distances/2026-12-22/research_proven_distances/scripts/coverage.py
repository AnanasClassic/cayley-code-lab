"""Coverage is a property of a specified support, not a transfer rule. No distance solver.
Direct, product, direct sum and binary Plotkin paths are counted ONCE per target pair.
"""
from shared import *
from collections import Counter,defaultdict
from functools import lru_cache
from itertools import product,combinations_with_replacement

def nk(r):return int(r['n']),int(r['k'])
@lru_cache(None)
def divisors(n):return [a for a in range(1,n+1) if n%a==0]
@lru_cache(None)
def options(n,k):
 return [((a,b),(n//a,k//b))for a in divisors(n)[1:-1]for b in divisors(k)if b<=a and k//b<=n//a and (a,b)<=(n//a,k//b)]

def group(items):
 m=defaultdict(set)
 for n,k,d in items:m[n,k].add(d)
 return dict(m)
def unite(*gs):return group((n,k,d)for g in gs for (n,k),ds in g.items()for d in ds)
def packs():
 cat=read(D/'catalog_final.csv');cip=read(D/'duplichan_parameters.csv');strict=read(D/'strict_examples.csv');F=read(D/'evidence_status.csv');add=read(D/'additional_collections.csv');V1=read(D/'v1_final.csv')
 catA=group((*nk(r),int(r['declared']))for r in cat if r['final']=='A2');catR=group((*nk(r),int(r['declared']))for r in cat if r['role']!='word only')
 assert len(catR)==140 and set(catR)=={nk(r)for r in read(PROJ/'catalog.csv')if r['d_exact_reported']}
 d1,d2=[group((*nk(r),int(r['d_reported']))for r in cip if r['source']==j)for j in ('D102','D20')]
 strict=group((*nk(r),int(r['d']))for r in strict);small=group((*nk(r),int(r['d']))for r in read(D/'small_spectra.csv')if r['source']=='D102')
 linked=group((*nk(r),int(r['exact']))for r in F if r['exact'] and r['source']);S_other=group((*nk(r),int(r['independent_d']))for r in add if r['independent_d']and r['k']==r['rank'])
 assert len(catA)==38 and all((p in d2 and ds<=d2[p])for p,ds in d1.items());G=dict(C=catR,D102=d1,CD102=unite(catR,d1),D20=d2,CD20=unite(catR,d2),C_A=catA,D102_small=small,S=strict,CS=unite(catA,strict),SL=unite(strict,linked),CSL=unite(strict,catA,linked),CSLX=unite(strict,catA,linked,S_other))
 return F,G

def forms(p,g,op,by_n=None):
 n,k=p
 if op=='tensor':return [(a,b)for a,b in options(n,k)if a in g and b in g]
 if op=='sum':
  if n>max(z[0]for z in g)*2:return []
  return [(a,(n-a[0],k-a[1]))for a in g if a<=(n-a[0],k-a[1])and(n-a[0],k-a[1]) in g]
 if op=='plotkin':
  return [((n//2,j),(n//2,k-j))for j in range(1,k)if (n//2,j)in g and (n//2,k-j)in g]if n%2==0 else []
 raise KeyError(op)

def dist(x,y,op):return x*y if op=='tensor'else min(x*(2 if op=='plotkin'else 1),y)

def run():
 F,G=packs();K=Counter(nk(r)for r in F);P=Counter((r['panel'],*nk(r))for r in F);Pcount=Counter(p[1:]for p in P);lengths={n for n,k in K};labels=[r for r in F if r['label']];la=[r for r in F if r['exact']];O=read(PROJ/'coverage.csv');assert P=={(r['panel'],*nk(r)):int(r['rows'])for r in O}and len(O)==len(P)
 assert all(int(r['matching_pairs'])==len(forms(nk(r),G['C'],'tensor'))for r in O)
 pred={};parts=[];examples=[];M={};sum_rows=[];trace=[];thresholds=[];distr=[]
 def save(name,ps,t='',L=None):
  pred[name]=set(ps);ls={n for n,k in ps} if L is None else L
  sum_rows.append(dict(scenario=name,definition=t,unique_n=len(lengths&ls),pairs_n_only=sum(n in ls for n,k in K),exact_nk=len(ps),exact_panel_nk=sum(Pcount[p]for p in ps),rows_at_nk=sum(K[p]for p in ps),new_nk_over_direct=len(ps-pred[name.split('_')[0]+'_direct'])if name.split('_')[0]+'_direct' in pred and name.split('_')[0] in ('S','D20','D102','CD102','CD20','C','CS','SL','CSL','CSLX') else '',n_denom=len(lengths),pair_denom=len(K),panel_pair_denom=len(P),row_denom=len(F)))
 for name,g in G.items():
  ns={n for n,k in g};ps=set(g)&K.keys();save(name+'_direct',ps,'direct',ns);tots=set(ps);lengthset=set(ns);rd={bin10(k,n)for n,k in g};dd={bin10(d,n)for (n,k),ds in g.items()for d in ds};delta=lambda r:bin10(int(r['label']),nk(r)[0])
  for L,ref in [('A+B',labels),('A',la)]:
   distr.append(dict(source=name,mode='direct',labels=L,families='cyclic only'if name in {'S','D20','D102','SL'}else 'mixed/other',n=len(ns),nk=len(g),triples=sum(map(len,g.values())),rate_bins=' '.join(map(str,sorted(rd))),pairs_rate=sum(bin10(k,n)in rd for n,k in K),rows_rate=sum(bin10(k,n)in rd for r in F for n,k in [nk(r)]),delta_bins=' '.join(map(str,sorted(dd))),rows_delta=sum(delta(r)in dd for r in ref),row_label_den=len(ref),rows_nk_delta=sum(any(bin10(d,nk(r)[0])==delta(r)for d in g.get(nk(r),set()))for r in ref),rows_nkd=sum(int(r['label'])in g.get(nk(r),set())for r in ref)))
  for op in ('tensor','sum','plotkin'):
   if op!='tensor' and name not in {'C','CD102','CD20','S','CSL','CSLX'}:continue
   ls={n for n in lengths if any(a in ns and n//a in ns for a in divisors(n)[1:-1])}if op=='tensor'else ({i+j for i in ns for j in ns} if op=='sum' else{2*i for i in ns});rows={};best={};maxlo={}
   for p in sorted(K):
    z=forms(p,g,op)
    if not z:continue
    ds={dist(d,e,op) for a,b in z for d in g[a] for e in g[b]};rows[p]=ds;maxlo[p]=max(min(max(g[a]),max(g[b]))for a,b in z)
    def key(ab):
     a,b=ab;x=max(g[a]);y=max(g[b]);return dist(x,y,op),min(x,y),a,b
    a,b=max(z,key=key);da=max(g[a]);db=max(g[b]);ds2=sum(len(g[h]) for h in [a,b]);assert dist(da,db,op)==max(ds)
    examples.append(dict(scenario=name,op=op,n=p[0],k=p[1],n1=a[0],k1=a[1],d1=da,n2=b[0],k2=b[1],d2=db,max_d=max(ds),available_d=' '.join(map(str,sorted(ds))),factor_parameter_options=len(z),best_min_component_d=maxlo[p]))
   Q=set(rows);save(name+'_'+op,Q,op,ls);tots|=Q;lengthset|=ls
   save(name+'_'+op+'_direct',ps|Q,op+' or direct',ls|ns)
   if op=='tensor':
    for threshold in range(2,max(maxlo.values(),default=1)+2):
     qq={p for p,v in maxlo.items()if v>=threshold};thresholds.append(dict(source=name,min_each_d=threshold,pairs=len(qq),panel_pairs=sum(Pcount[p]for p in qq),rows=sum(K[p]for p in qq)))
   for L,ref in [('A+B',labels),('A',la)]:
    ddb={bin10(d,n)for (n,k),ds in rows.items()for d in ds};rr={bin10(k,n)for n,k in Q}
    distr.append(dict(source=name,mode=op+' on target nk only',labels=L,families='construction',n=len({n for n,k in Q}),nk=len(Q),triples=sum(map(len,rows.values())),rate_bins=' '.join(map(str,sorted(rr))),pairs_rate=sum(bin10(k,n)in rr for n,k in K),rows_rate=sum(bin10(k,n)in rr for r in F for n,k in [nk(r)]),delta_bins=' '.join(map(str,sorted(ddb))),rows_delta=sum(delta(r)in ddb for r in ref),row_label_den=len(ref),rows_nk_delta=sum(any(bin10(d,nk(r)[0])==delta(r)for d in rows.get(nk(r),set()))for r in ref),rows_nkd=sum(int(r['label'])in rows.get(nk(r),set())for r in ref)))
  if name in {'C','CD102','CD20','S','CSL','CSLX'}:save(name+'_four',tots,'direct or tensor or sum or Plotkin',lengthset)
 for tag,test in [('arithmetic',lambda n,k:True),('proper',lambda n,k:k<n),('both_k2_proper',lambda n,k:1<k<n),('necessary_d3',lambda n,k:n<2**(n-k))]:
  ps={p for p in K if any(test(*a)and test(*b)for a,b in options(*p))};ls={n for n in lengths if len(divisors(n))>2};save('limit_'+tag,ps,'two factors: '+tag,ls)
 bound=pred['limit_arithmetic'];z={p for p in K if len(divisors(p[0]))==2};assert not z&bound
 save('controls',set(K),'BCH subcodes, no code transfer');save('orig_has_A',{nk(r)for r in la},'at least one original with A at nk');save('orig_has_AB',{nk(r)for r in labels},'at least one original with A or B at nk')
 for t in sum_rows:
  if t['scenario'].startswith(('C_A_','D102_small_')):t['new_nk_over_direct']=len(pred[t['scenario']]-pred[('C_A'if t['scenario'].startswith('C_A_')else'D102_small')+'_direct'])
  if t['scenario'].startswith('orig_'):t['definition']+='; rows_at_nk counts ALL rows, not instances with proof'
 put(A/'coverage.csv',sum_rows);put(A/'component_thresholds.csv',thresholds);put(A/'construction_examples.csv',examples);put(A/'bin_coverage.csv',distr)
 exact=Counter(nk(r)for r in la);link=Counter(nk(r)for r in F if r['source']);grades=Counter(nk(r)for r in labels)
 put(A/'coverage_by_pair.csv',(dict(n=n,k=k,rows=count,panel_pairs=Pcount[n,k],A_original=exact[n,k],AB_original=grades[n,k],linked_D102=link[n,k],n_prime=int(len(divisors(n))==2),**{s:int((n,k)in hits)for s,hits in pred.items()})for (n,k),count in sorted(K.items())))
 st=[]
 for p in sorted({r['panel']for r in F})+['TOTAL']:
  f=[r for r in F if r['panel']==p or p=='TOTAL'];ks={nk(r)for r in f}
  for scen,hits in pred.items():
   st.append(dict(panel=p,scenario=scen,rows=len(f),unique_pairs=len(ks),pairs_covered=len(ks&hits),rows_at_pair=sum(nk(r)in hits for r in f)))
 put(A/'coverage_by_panel.csv',st)
 keys=['C_tensor','D102_tensor','CD102_tensor','CD102_tensor_direct','CD20_tensor_direct','S_direct','S_tensor','limit_arithmetic','limit_proper'];summary={k:len(pred[k])for k in keys};assert [summary[k]for k in keys[:4]]==[1,4,22,55];summary.update(prime_pairs=len(z),prime_lengths=len({n for n,k in z}),composite_obstructions=len(K)-len(z)-len(bound),pairs=len(K),panels=len(P),rows=len(F));print(summary);dump(V/'coverage.json',summary)
if __name__=='__main__':run()
