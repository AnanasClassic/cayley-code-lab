with (out/'web-curves.csv').open('w')as fh:
 w=csv.writer(fh);w.writerow(['group','matrix','seed','method','target_weight','hit','first_hit_seconds','budget_seconds'])
 for (i,seed),a in sorted(webhits.items()):
  if not ref[i]['exact']:continue
  for m in warm:
   t=a[m];w.writerow([ref[i]['group'],i,seed,names[m],ref[i]['reference'],int(t<=1),t if t<=1 else '',1])
with (out/'scale-by-rate.csv').open('w') as fh:
 w=csv.writer(fh);w.writerow(['matrix','family','n','k','method','target','hit','first_hit_seconds','weight_at_120s'])
 for l,f,k,i,j,m,t,v,weight in rows:
  if l=='SCALE360':w.writerow([i,*i.split('-')[1:4],names.get(m,m).replace('¹',''),t,int(v!=None),v,weight])
with (out/'scale-budget.csv').open('w') as fh:
 w=csv.writer(fh);w.writerow(['family','seconds','method','mean_gap_bits','target_hits','matrices','mean_weight_minus_SUM'])
 for family in ['dense','regular','all']:
  mask=np.array([family=='all' or family in i for i in ids])
  for m in W:
   if m=='BP-OSD':continue
   gap=W[m][mask]-target[mask,None]
   for t,v,h,dif in zip(ts,gap.mean(0),(gap==0).sum(0),(W[m][mask]-W['SUM'][mask]).mean(0)):
    w.writerow([family,t,names.get(m,m).replace('¹',''),v,h,mask.sum(),dif])
