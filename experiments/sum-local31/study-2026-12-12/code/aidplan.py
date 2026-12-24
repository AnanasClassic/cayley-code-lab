from bundleplan import methods,Path,json,make
from blendholdplan import configure,blend
def label(m,d=0,b=0):return 'a-'+str(d)+'-'+str(b)+configure(m,rule=1,keep=0)[1:]
def design():
    z={}
    for d,b in ((0,0),(1,0),(2,0),(2,3),(3,3),(4,3)):
        for g,k in ((5,3),(6,3),(6,4)):
            for t in (18,19):
                for split in (39,50):
                    for ratio in (90,150):
                        m=configure(blend(1,g,k,t,3,ratio,split,4),keep=0)
                        z[f'{d}{b}-'+m[6:]]=label(m,d,b)
    assert len(set(z.values()))==len(z)==144
    return z
def dev():
    cases=json.load(open('blenddev.json'));d=design()
    print(len(cases),len(d),list(d.items())[:2])
    Path('aiddev.json').write_text(json.dumps(cases,indent=2)+'\n')
    make('aiddev',[x['id']for x in cases],[41281561,41281562],list(d.values()),.69,19325801)
if __name__=='__main__':dev()
