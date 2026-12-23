from divfitplan import design,make,json
from geoval import policy,mode
from pathlib import Path
C=['prior','physical','whole','support','local']
def block(arm,grid,period):
    spec={'physical':(50,0),'whole':(52,0),'support':(59,0),'local':(59,3)}
    scheme,rule=spec[arm]
    return policy(mode(scheme,0,period,2,grid)+f'.{rule}.0',prefer=6)
def arms():
    d=design()
    arms={'prior'+k[4:]:v for k,v in d.items()if k.startswith('part')}
    for name in C[1:]:
        for g in range(4):
            for i,j in enumerate((128,1024,4096)):
                arms[name+str(g)+str(i)]=block(name,g,j)
    assert len(arms)==len(set(arms.values()))==60
    return arms
if __name__=='__main__':
    H=json.load(open('matfit.json'))
    assert len(H)==144 and len(set(v['family']for v in H))==16
    make('matfit',[v['id']for v in H],[98210541,98210542],list(arms().values()),15.,5228933)
