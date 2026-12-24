"""Fresh sparse generalization sample. No target information."""
from energyplan import GROUPS,modify,graph,audit,write_case,make,Path,json
SHAPES=[(3,6,103),(3,7,139),(4,7,113),(4,8,83),(4,10,101),
        (5,8,89),(5,10,67),(5,11,89),(6,10,83),(7,11,89)]
MODES=[f'{i}-{m}'for i in ('hit','all','common')for m in ('P','L','S','T','N','log','rich','corr','zero')]+['i-4-10-0-0']
def build(label='polhold'):
    prev=set()
    for f in Path('.').glob('*.json'):
        if f.stem==label:continue
        p=json.load(open(f))
        if isinstance(p,list):
            for v in p:
                if isinstance(v,dict):prev.add(v.get('rref_sha256',v.get('rref')))
    obj=[]
    for i,g in enumerate(GROUPS):
        for z0,(J,L,z)in enumerate(SHAPES):
            for h in range(3):
                s=517236201+i*10000+z0*100+h
                if g in ('QC','layered'):
                    H=graph(J,L,z,g,s);audit(H,J,L,z)
                else:H,_=modify(J,L,z,g,s)
                write_case(obj,label+f'{len(obj):03d}',H,label,g,s,None,'unlabeled')
                x=obj[-1]
                x.update(J=J,L=L,z=z,params={},r=x['n']-x['k'])
                assert x['rref_sha256'] not in prev and x['n']<=1024
                prev.add(x['rref_sha256'])
        print(g,len(obj),flush=True)
    Path(label+'.json').write_text(json.dumps(obj,indent=2)+'\n')
    make(label,[v['id']for v in obj],[55212441,55212442,55212443],MODES,4,39262603,rounds=4096)
if __name__=='__main__':build()
