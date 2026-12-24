from matchplan import *
def method(family,g,c,tau,q,ratio=100,split=50,steps=4,keep=None):
    if keep is None:keep=q
    return '-'.join(map(str,('a',family,g,c,tau,q,keep,ratio,split,steps)))
def grid3():
    L=[(4,2),(5,3),(5,2),(6,3),(6,2),(6,4)]
    return dict(block=[method(0,g,g,t,q,r)for g in(3,4,5,6)for t in(17,19,21)for q in range(2)for r in(50,100,200)],
        linear=[method(0,g,c,t,q,r)for g,c in L for t in (18,20)for q in range(2)for r in(50,100,200)],
        ball=[method(1,g,c,t,q,r)for g,c in L for t in (18,20)for q in range(2)for r in(50,100,200)])
def dev():
    f=Path('matchdev.json')
    z=Path('neighdev.json');z.write_bytes(f.read_bytes())
    H=json.loads(z.read_bytes());g=grid3()
    full=sum(g.values(),[])
    assert len(set(full))==len(full)==216
    assert min(x['r']for x in H)>=80
    make('neighdev',[o['id']for o in H],[6120741,6120742],full,.75,81639621)
if __name__=='__main__':dev()
