from pathlib import Path
import json,random,hashlib
from fractions import Fraction
def arms():
    d={}
    def add(tag,pack,pilot=0,skip=0,fixed=False,goal='span',m='4:22',style=3):
        d[tag]=dict(pack=pack,pilot=pilot,skip=skip,fixed=fixed,goal=goal,method=m,style=style)
    for t in ('one','two','three','best3','pick'):add(t,t)
    add('dimension','one',fixed=True)
    add('uniform3','one',m='3:16')
    add('pilot','pick',pilot=96)
    add('records','pick',pilot=96,skip=1)
    add('chains','pick',pilot=96,skip=2)
    add('quick','pick',pilot=36,skip=2)
    add('pairs','pick',pilot=96,skip=2,style=0)
    add('min1','one',goal='minimum')
    add('minPick','pick',goal='minimum')
    return d
def freeze():
    label='assurehold';p=Path('results',label,'plan.json');p.parent.mkdir(parents=True,exist_ok=True)
    H=json.load(open(label+'.json'));A=arms();rng=random.Random(741930868);g=[]
    for h in H:
        T=[t for t in A if h['space']=='kernel' or A[t]['goal']!='minimum']
        for s in (140298812,140298813,140298814):g.append([h['id'],s,rng.sample(T,len(T))])
    rng.shuffle(g)
    out=dict(arms=A,seconds=1.6,limit=4000,alpha='1/100000',stake='99/100',groups=g)
    if p.exists():assert out==json.loads(p.read_bytes())
    p.write_text(json.dumps(out,indent=1)+'\n')
    print(label,len(H),len(g),sum(len(z[2])for z in g),'trials')
if __name__=="__main__":freeze()
