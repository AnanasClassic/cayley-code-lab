from pjoinplan import *
def kind(h):
    x=h['params']['location']
    return 'near' if x in (8,11,15,18)else 'close'if x in (0,4)else 'rest'
def arms():
    d=design()
    t=json.load(open('tables/pjoindev-winners.json'))['all']
    out=dict(four=d[t['c1']],two=d[t['c0']],mix=d[t['g9']],budget4=arm(1,64,19,t=65536),budget2=arm(0,88,16,t=65536),
             tuned2=arm(0,64,19,t=4096),fast4=d[t['h']],earlier=original()['long'],joint=original()['joint'],
             main=original()['main'],inner=original()['inner'],plain=original()['plain'],raw=original()['raw'],
             top=arm(3,64,19,t=128),random=arm(3,64,19,t=128,view=2),full=arm(3,64,19,t=128,view=4))
    assert out['four']==arm(1,64,19,t=4096)and out['two']==arm(0,88,16,t=4096)
    for k in ('fast4','four','two','top'):out['scalar-'+k]='z-'+out[k]
    return out
def freeze():
    A=arms();M=list(dict.fromkeys(A.values()));print(len(M),'methods')
    assert len(M)==len(A)==20
    names=[v['id']for v in json.load(open('pjoinhold.json'))]
    make('pjoinhold',names,[14319835,14319836,14319837],M,2.,858641511)
if __name__=="__main__":freeze()
