from publicstats import *
_,a=targets();L=[dict(name=i,weight=h['target'],events=[[0.375,h['target'],[]]],method=m,seed=j)for i,h in a.items()for m in ('local','QDistEvol','GEStim')for j in range(1 if m in STIM else 3)]
b,c,d=summary(a,make_x(a,L))
assert all(r['hit_rate']==1 and r['mean_time']==.375 for r in b) and all(r['hits']==(r['seconds']>=.375)*r['runs']for r in c)
assert all(y['lo']==y['hi']==y['delta']==0 for y in boot(a,d))
assert L[0]['name']=='CT_5'
L[0].update(weight=None,events=[])
b,c,d=summary(a,make_x(a,L))
assert next(v['hit']for v in b if v['stratum']=='exact153'and v['method']=='local')==458
assert next(v['losses']for v in boot(a,d)if v['stratum']=='exact153'and v['other']=='GEStim'and v['metric']=='hit')==1
print('test metrics validated',len(b),len(c))
