from veilplan import *
def arms(block=None):
    if not block:block=json.load(open("tables/veildev-winners.json"))['all']['grid']
    base=design()[block]
    sp=int(base.split('/')[3]);dp=int(base.split('/')[2])
    def arm(f=29,need=65,walk=H,local=E,depth=dp,small=sp,dense=D):
        return suite(f|32 if f&4 and f!=93 else f,depth,small,need,dense,walk,local)
    top=H.replace("hit-","top-")
    neutral='hit-zero-8-2-3-18-100-64-256-2048-135'
    n=neutral.replace('hit-','top-')
    ans=dict(guide=arm(),direct=arm(1),older=U,previous=arm(11),priorplus=arm(31),
             omit=arm(13),noactive=arm(5),allrows=base,short=arm(93),
             hidden=arm(21,local="none"),neutral=arm(21,walk=neutral,local="none"),
             corr=arm(21,walk=R,local="none"),noimpulse=arm(21),noleaves=arm(29,local="none"),
             top=arm(21,walk=top,local="none"),unbiased=arm(21,walk=n,local="none"),
             shown=arm(265),showntop=arm(257,walk=top,local="none"),shownwalk=arm(257,local="none"),
             shallow=arm(depth=8),deep=arm(depth=64),strict=arm(need=92),soft=arm(need=40),
             aligned=arm(21,walk=top.replace("-8-2-","-8-1-"),local="none"),
             unaligned=arm(21,walk=n.replace("-8-2-","-8-1-"),local="none"))
    assert ans["guide"]==design()["independent"]
    return ans
def freeze():
    items=json.load(open('veilhold.json'))
    A=arms();M=list(dict.fromkeys(A.values()))
    print('policy',A['guide'],'arms',len(M))
    make('veilhold',[v['id']for v in items],[83143021,83143022,83143023],M,2.4,984978113,rounds=1024)
if __name__=="__main__":freeze()
