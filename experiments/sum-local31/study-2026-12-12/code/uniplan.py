from panels import *
from launch import make
from holdout import SD
from genplan import G
from grantplan import j
def u(d=1,s=2,l=50,f=0,neg=4,order=0,r=128,a=0,struct=3,v=0):
    return '-'.join(map(str,('u',d,s,l,f,neg,order,r,a,struct,v)))
def specpilot(i):
    n=[348,392,444,480,408,468][i%6]
    return n,round(n*[.5,.4,.58,.52,.62,.47][i%6])
def val():
    extra=build('uniadd',658278172,['mixed-rows','swaps','permutations','qc-sparse','irregular'],6,specpilot,True)
    base=json.load(open('spdev.json'))+json.load(open('mixdev.json'))
    data=base+[dict(x,sha256=x['sha'],rref_sha256=x['rref'],target=None,target_kind='unlabeled',J=x['params'].get('j',0),L=x['params'].get('l',0),z=x['params'].get('z',0),stage='uniadd')for x in extra]
    Path('unidev.json').write_text(json.dumps(data,indent=2))
    return [x['id']for x in data]
def umethods():
    return list(dict.fromkeys([SD,u(l=0),u(),u(a=1),u(f=1),u(f=1,neg=10,order=1)]+
        [u(f=f,neg=n,order=q)for f in(4,16,64,256)for n,q in [(4,0),(10,1)]]+
        [u(s=s) for s in (0,1,3,4,5)]+[u(s=s,a=1)for s in(0,1,3,5)]+
        [u(a=1,l=l)for l in (30,40,65)]+[u(a=1,r=r)for r in(64,224)]+
        [u(s=3,l=35,v=1),u(s=5,v=1),u(s=2,v=4),u(s=1,v=1)]))
if __name__=='__main__':make('unidev',val(),[75231951,75231952],umethods(),1.4,838214)
