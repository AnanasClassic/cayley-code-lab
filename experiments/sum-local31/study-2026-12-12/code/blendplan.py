from neighplan import *
def blend(rule,g,k,t,pad=3,a=100,s=50,x=4):
    return 'b-'+str(pad)+method(rule,g,k,t,1,a,s,x)[1:]
def grid():
    # 3 x 3 designs for each of two thresholds, containing the previous
    # (50,100,4) as the central point. 72 settings per class.
    allm={}
    for rule in (0,1):
        widths=[(3,3),(4,4),(5,5),(6,6)] if not rule else [(4,2),(5,3),(6,3),(6,2)]
        for pad in (0,3):
            cls=('ball'if rule else 'direct')+str(pad)
            v=[]
            for g,k in widths:
                for t in (18,19):
                    for i,s in enumerate((42,50,58)):
                        for j,a in enumerate((74,100,135)):
                            steps=(1,4,10)[(i+j+2)%3]
                            v.append(blend(rule,g,k,t,pad,a,s,steps))
            assert len(v)==len(set(v))==72
            allm[cls]=v
    return allm
def dev():
    # A previous tuning split, held out from every subsequent test.
    f=Path('matchdev.json')
    z=Path('blenddev.json');z.write_bytes(f.read_bytes())
    H=json.loads(z.read_bytes());g=grid()
    full=sum(g.values(),[])
    assert len(set(full))==len(full)==288 and min(x['r']for x in H)>=80
    make('blenddev',[o['id']for o in H],[64610521,64610522],full,.65,427151936)
if __name__=='__main__':dev()
