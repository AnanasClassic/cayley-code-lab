"""Fresh confirmation at a 7.5x larger per-instance budget."""
from pano_plan import *
def scheme(i):
    n=[364,378,388,396,407,420,434,447,459,472,487,501][i]
    rate=[.39,.58,.49,.64,.45,.34][(i%6+i//6*3)%6]
    return n,round(rate*n)
def cases():return prepare('panolong',1269372103,GROUPS,12,scheme)
if __name__=='__main__':
    ms=[PRIMARY,'degree',L,SD,MLP,'rwAuto',u(s=2,a=1),u(s=5,a=1,struct=0),'race']
    make('panolong',cases(),[287931411,287931412,287931413],ms,30,276541923)
