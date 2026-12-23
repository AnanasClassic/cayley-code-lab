from bundleplan import methods,Path,json,make
from blendholdplan import configure,blend
def label(m,d=0,u=0,b=1,p=48):return '-'.join(map(str,('y',d,u,b,p)))+m[1:]
def design():
    z={}
    for tag,args in dict(base=(0,0),one=(1,1),two=(2,2),all=(2,3),short=(2,3,1,32),cheap=(1,1,3)).items():
        for g,k in ((4,4),(5,5),(6,3),(5,3)):
            for t in (17,18,19):
                for split,a,steps in ((42,80,10),(50,100,4),(58,135,4)):
                    m=blend(int(g!=k),g,k,t,3,a,split,steps)
                    z[tag+'-'+m[4:]]=label(m,*args)
    assert len(set(z.values()))==len(z)==216
    return z
def dev():
    cases=json.load(open('blenddev.json'));d=design()
    print(len(cases),len(d),list(d.items())[:2])
    Path('mirrordev.json').write_text(json.dumps(cases,indent=2)+'\n')
    make('mirrordev',[x['id']for x in cases],[7357251,7357252],list(d.values()),.68,482715201)
if __name__=='__main__':dev()
