from blendplan import *
def methods():
    return dict(B=blend(1,5,3,18,3,74,42,10),D=blend(0,5,5,19,3,100,50,4),
                V=blend(1,6,3,18,3,100,50,4),G=blend(0,4,4,19,3,100,50,4))
def label(m,s=0,b=0):return 'w-'+str(s)+'-'+str(b)+m[1:]
def design():
    z={}
    for tag,m in methods().items():
        for j in (0,1,6):z[tag+str(j)]=label(m,j)
        for j in(2,3,4,5):
            for b in ((25,50,75,100)if j==2 else (50,100)if j!=5 else (50,)):
                z[tag+str(j)+'-'+str(b)]=label(m,j,b)
        for b in (0,100,250,450,700):
            z[tag+'7-'+str(b)]=label(m,7,b)
    return z
def dev():
    cases=[x for f in ('pano','neighhold','fair')for x in json.load(open(f+'.json')) if x['family']=='repeated' and x['r']-x['n']//6>=80]
    assert len({x['rref_sha256']for x in cases})==len(cases)
    z=design();assert len(set(z.values()))==len(z)
    print(len(cases),len(z))
    Path('bundledev.json').write_text(json.dumps(cases,indent=2)+'\n')
    make('bundledev',[x['id']for x in cases],[79712021,79712022],list(z.values()),.65,74851312)
if __name__=='__main__':dev()
