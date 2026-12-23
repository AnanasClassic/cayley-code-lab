from bundleplan import methods,Path,json,make
from blendholdplan import configure,blend
def label(m,d=0):return 'j-'+str(d)+configure(m,rule=1)[1:]
def design():
    z={}
    for d in (-1,0,2,3):
        ks=[(3,3),(4,4),(5,5),(6,6)]if d==-1 else [(4,3),(5,4),(6,5),(6,3)]
        for g,k in ks:
            for t in (18,19):
                for split in (38,50,59):
                    for ratio in (80,112):
                        m=configure(blend(1,g,k,t,3,ratio,split,4),keep=0)
                        z['ADPI'[(-1,0,2,3).index(d)]+m[5:]]=label(m,max(0,d))
    assert len(set(z.values()))==len(z)==192
    return z
def dev():
    cases=json.load(open('blenddev.json'));d=design()
    print(len(cases),len(d),list(d.items())[:2])
    Path('duodev.json').write_text(json.dumps(cases,indent=2)+'\n')
    make('duodev',[x['id']for x in cases],[57829107,57829108],list(d.values()),.69,99978453)
if __name__=='__main__':dev()
