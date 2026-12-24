"""Balanced non-cryptographic coding theory study. All solvers see H and the timer only."""
from panels import *
from launch import make
from uniplan import u
from holdout import SD,SUM,MLP
GROUPS=families+['mixed-rows','swaps','qc-sparse']
L='l-1-4-20-4-100-50-64-0'
def spec(i):
    n=[282,296,305,314,322,331,344,357,369,372,383,390,397,403,415,428,437,448,457,465,476,484,495,506][i]
    rate=[.46,.32,.54,.39,.68,.60][(i%6+i//6)%6]
    return n,round(rate*n)
def prepare(label,base,groups,count,scheme):
    extra=build(label,base,groups,count,scheme,True)
    data=[dict(x,sha256=x['sha'],rref_sha256=x['rref'],target=None,target_kind='unlabeled',J=x['params'].get('j',0),L=x['params'].get('l',0),z=x['params'].get('z',0),stage=label)for x in extra]
    prev=set()
    for f in Path().glob('*.json'):
        if f.stem==label:continue
        row=json.loads(f.read_text())
        if not isinstance(row,list):continue
        for v in row:
            if isinstance(v,dict):
                z=v.get('rref_sha256',v.get('rref'))
                if z:prev.add(z)
    for v in data:
        assert v['rref']not in prev,(v['id'],'repeated')
        assert v['r']>=64 and 20<v['k']<=512 and v['n']<=512,(v['id'],v['n'],v['r'],v['k'])
        prev.add(v['rref'])
    Path(label+'.json').write_text(json.dumps(data,indent=2)+'\n')
    print('other and current kernel signatures',len(prev))
    return [v['id']for v in data]
def large():
    return prepare('pano',912472089,GROUPS,24,spec)
if __name__=='__main__':large()
