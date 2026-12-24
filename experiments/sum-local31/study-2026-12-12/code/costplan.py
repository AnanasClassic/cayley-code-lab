from bundleplan import methods,make,Path,json
def label(m,d=1,p=50,g=0,o=1):
    return '-'.join(map(str,('c',g,d,p,o)))+m[1:]
def design():
    out={}
    for tag,m in methods().items():
        def add(d,p,g=0,o=1):
            t=f'{tag}-{d}-{p}-{g}-{o}'
            out[t]=label(m,d,p,g,o)
        for g in (0,1):
            for d in (0,1,4):
                for p in (25,50,75):add(d,p,g)
        for d in (2,3,5):add(d,50)
        add(1,0);add(1,100);add(1,50,0,0)
    assert len(set(out.values()))==len(out)==96
    return out
def dev():
    cases=json.load(open('localdev.json'));d=design()
    print(len(cases),len(d))
    Path('costdev.json').write_text(json.dumps(cases,indent=2)+'\n')
    make('costdev',[x['id']for x in cases],[58445801,58445802],list(d.values()),.72,47227654)
if __name__=='__main__':dev()
