"""Matched work on the 96 new local-product inputs, independent of MATFIT."""
import json,random,collections
from pathlib import Path
from matfitplan import policy,mode
SEEDS=(69241181,69241182,69241183)
STEPS=4096
def arms():
    def block(d,i=59,t=0):
        return policy(mode(i,t,1024,2,1)+f'.{d}.0',prefer=5)
    return dict(physical=block(0,50),whole=block(0,52),support=block(0),
                thermal=block(0,55,92),identity=block(1),independent=block(2),local=block(3),arbitrary=block(5))
def plan():
    A=arms();rng=random.Random(63112447)
    H=[v for v in json.load(open('matlong.json'))if 'M'in v['params'] and 'classes' in v['params']]
    assert len(H)==96 and sorted(collections.Counter(v['family']for v in H).values())==[6]*16
    groups=[[v['id'],s,rng.sample(list(A.values()),len(A))] for v in H for s in SEEDS]
    rng.shuffle(groups)
    return H,dict(groups=groups,rounds=STEPS,seconds=120.,methods=A)
def save(p,v):
    p=Path(p);p.parent.mkdir(parents=True,exist_ok=True)
    s=json.dumps(v,indent=2)+'\n'
    if p.exists():assert p.read_text()==s
    else:p.write_text(s)
if __name__=='__main__':
    H,P=plan();save('matwork.json',H);save('results/matwork/plan.json',P)
    print(len(H),'inputs',len(P['groups'])*len(P['methods']),'searches')
