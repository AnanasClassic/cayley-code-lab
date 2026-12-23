from rebuilddevplan import *
from suiteplan import A as logrule
def arms():
    d=design();winner=json.load(open('tables/rebuilddev-winners.json'))['all']
    assert winner['all']==winner['u0']=='u0-3' and winner['g0']=='g0-64' and winner['g3']=='g3-64'
    A=dict(primary=d[winner['all']],g2=d[winner['g0']],g3=d[winner['g1']],g4=d[winner['g3']],
           joint=d[winner['u1']],mix=d[winner['u2']],prior=policy(0,32,12,65),
           direct=suite(1),whole=policy(35,40,12,45,flags=45),basic=policy(0,40,12,45),earlier=policy(3,40,12,45),
           even=policy(35,64,12,45),more=policy(35,96,12,45),two=policy(0,128,12,45),
           large=policy(35,40,14,45),extra=policy(3,64,14,45),small=policy(35,40,10,45),
           third=d['u0-2'],low=policy(35,40,12,30),high=policy(35,40,12,65),uniform=policy(35,40,12,45,walk=R),
           sparse=policy(35,40,12,45,walk=logrule),zero=policy(35,40,12,45,flags=53,local='none',walk='hit-zero-8-2-3-18-100-64-256-2048-135'),
           bias=policy(35,40,12,45,flags=53,local='none'))
    assert len(A)==len(set(A.values()))==24
    return A
def freeze():
    items=json.load(open('rebuildhold.json'));A=arms()
    make('rebuildhold',[x['id']for x in items],[97761410,97761411,97761412],list(A.values()),2.8,3346680)
if __name__=="__main__":freeze()
