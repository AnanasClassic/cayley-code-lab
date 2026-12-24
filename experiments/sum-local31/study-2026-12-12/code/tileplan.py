from bundleplan import methods,Path,json,make
from blendholdplan import configure,blend
def label(m,d=0,u=0,b=2,p=48):return '-'.join(map(str,('j',d,u,b,p)))+configure(m,keep=0)[1:]
def design():
    z={}
    groups=dict(base=(0,0),one=(1,1),two=(2,1),three=(3,1),four=(4,1),
                cost2=(2,1,1),cost3=(3,1,1),cost4=(4,1,1),paid2=(2,1,4),paid3=(3,1,4),paid4=(4,1,4),all3=(3,2))
    for tag,args in groups.items():
        for g,k in ((4,4),(5,5),(6,3),(5,3)):
            for t in (17,18,19):
                for split,a,steps in ((50,100,4),(58,135,4)):
                    m=blend(int(g!=k),g,k,t,3,a,split,steps)
                    z[tag+'-'+m[4:]]=label(m,*args)
    assert len(set(z.values()))==len(z)==288
    return z
def dev():
    cases=json.load(open('blenddev.json'));d=design()
    print(len(cases),len(d),list(d.items())[:2])
    Path('tiledev.json').write_text(json.dumps(cases,indent=2)+'\n')
    make('tiledev',[x['id']for x in cases],[995231201,995231202],list(d.values()),.58,65148623)
if __name__=='__main__':dev()
