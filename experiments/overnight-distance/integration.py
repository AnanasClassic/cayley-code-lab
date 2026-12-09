"""Small end-to-end dependency test using real solvers and shortened budgets."""
import night as t
from pathlib import Path
assert t.OUT.name=='integration'
t.DEV=['H-100','BZ_23']
t.META={n:t.META[n] for n in t.DEV+['fresh00']}
t.panel=lambda:t.DEV
original=t.grid
def tiny(stage,names,methods,reps,sec,seed,arms=None):
 ms={'A':['rw5','full:2'],'B':['inter:2:3:1','inter:3:3:1'],'C1':['vote:3:3:2:25','random:3:3:2:25'],'C2':['full:2','rw5'],'DEF':['rw5','td','q','joint'],'G':['rw5','joint'],'G300':['rw5']}.get(stage,methods)
 return original(stage,names,ms,1,.35,seed,arms)
t.grid=tiny
for s in ('A','B','C','DEF','G'):t.main(s)
for p in t.OUT.glob('*.plan'):
 assert len(list(t.rows(p.stem)))==len(t.get(p))
assert t.get(t.OUT/'selection.json')['arms']
print('PASS stage selection and transfer')
