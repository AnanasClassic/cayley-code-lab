from bundleplan import methods,make,Path,json
def label(m,d=1,p=100,c=100,w=10,a=20):
    return '-'.join(map(str,('t',d,w,a,c,p)))+m[1:]
def design():
    d={}
    for tag,m in methods().items():
        def add(key,v): d[tag+'-'+key]=v
        add('plain',label(m,0));add('random',label(m,3));add('all-sig',label(m,2))
        for h in (0,25,50,75,100):
            for c in (50,100):
                add(f'row{h}-lock{c}',label(m,1,h,c))
        for w in (2,4,6,8):add(f'limit{w}',label(m,1,100,w=w))
        for p in (0,100):add(f'short{p}',label(m,1,p,a=5))
    assert len(set(d.values()))==len(d)
    return d
def dev():
    cases=json.load(open('localdev.json'));d=design()
    print(len(cases),len(d))
    make('localdev',[x['id']for x in cases],[22652781,22652782],list(d.values()),.72,725514652)
if __name__=='__main__':dev()
