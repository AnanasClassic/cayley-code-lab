from bundleplan import methods,Path,json,make
from blendholdplan import configure
def label(m,d=0,b=0,pr=0,rot=0):
    return '-'.join(map(str,('v',d,b,pr,rot)))+m[1:]
def design():
    z={}
    from math import sqrt
    for prefix,m in methods().items():
        v=m.split('-');s=int(v[-2])/100
        for direction in (0,1,2):
            for e in ((0,) if direction==0 else (15,35,60,100)):
                def split(c):
                    # keep insertions per query close to those of the disjoint reference
                    d=(s/(1-s))**(1 if direction==1 else -1)
                    x=sqrt((c/100)**2+d*d)-c/100
                    return round(100*(x if direction==1 else 1)/(1+x))
                t=split(e)if e else round(s*100)
                def put(t,pr=0,o=0,f=direction):
                    k='-'.join(map(str,(prefix,f,e,t,pr,o)))
                    z[k]=label(configure(m,split=t),f,e,pr,o)
                put(t);put(t,o=1)
                if direction:
                    if e!=100:put(t,f=direction+2)
                    if direction==1:put(t,pr=1)
                    if t!=round(s*100):put(round(s*100))
                else:
                    for alt in [-10,10,-5,5]:put(t+alt)
    assert len(set(z.values()))==len(z)
    return z
def dev():
    cases=json.load(open('blenddev.json'));d=design()
    print(len(cases),len(d),list(d.items())[:5])
    Path('braiddev.json').write_text(json.dumps(cases,indent=2)+'\n')
    make('braiddev',[x['id']for x in cases],[13290021,13290022],list(d.values()),.72,977512356)
if __name__=='__main__':dev()
