from suiteplan import *
from launch import make
Y='y-1-1-3-48-3-1-6-3-19-1-1-135-58-4'
P='pc-1-4-25-1-3-1-6-3-18-1-1-100-50-4'
def design():
    d={}
    for i,den in enumerate([D,Y,J]):
        for j,(walk,imp)in enumerate([(H,8),(R,8),(H,0),(A,8)]):
            d[f'regular{i}{j}']=suite(3+imp,depth=0,dense=den,walk=walk,local='none')
        for j,(high,depth,walk,local,small,need)in enumerate([(0,32,H,E,12,65),(35,40,H,P,12,45),(35,40,R,E,12,45),(3,32,H,P,12,65)]):
            for name,bit in [('whole',0),('part',16)]:
                d[f'{name}{i}{j}']=suite(45+bit+256*high,depth,small,need,den,walk,local)
    assert len(set(d.values()))==len(d)==36
    return d
def freeze():
    A=json.load(open("divfit.json"))
    assert len(A)==192
    make('divfit',[v['id']for v in A],[491764023,491764024],list(design().values()),1.5,451982712)
if __name__=="__main__":freeze()
