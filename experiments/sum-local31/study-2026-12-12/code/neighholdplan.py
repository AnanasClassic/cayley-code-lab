"""Frozen comparison of neighbourhoods after equal tuning."""
from neighplan import *
def shape(j):
    n=297+7*j
    return n,round(n*[.33,.40,.48,.54,.60,.66][(j+2*(j//6))%6])
def arms():
    p=json.load(open('tables/neighdev-winners.json'))
    B=p['ball'];D=p['block'];L=p['linear']
    assert B==method(1,6,3,18,1) and D==method(0,4,4,19,1)and L==method(0,5,3,18,1)
    out=dict(B=B,D=D,L=L)
    for g,tau in [(6,18),(5,18),(6,20),(5,20)]:
        for i,k in enumerate(('cube','ball')):out[k+str(g)+'-'+str(tau)]=method(i,g,3,tau,1)
        out['block'+str(g)+'-'+str(tau)]=method(0,g,g,tau,1)
    out.update(previous=method(0,4,4,20,1),direct=method(0,4,4,20,0),q18=method(0,4,4,18,1))
    for k in ('B','D','L','cube6-18','block6-18'):out['scalar-'+k]='z'+out[k][1:]
    return out
def freeze():
    names=prepare('neighhold',672981451,DENSE,30,shape)
    a=json.load(open('neighhold.json'))
    print([(k,min(x[k]for x in a),max(x[k]for x in a))for k in ('n','k','r')])
    assert len(names)==300 and min(x['r']for x in a)>=80
    make('neighhold',names,[66520343,66520344,66520345],list(dict.fromkeys(arms().values())),4,522183114)
if __name__=='__main__':freeze()
