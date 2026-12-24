"""Fresh sparse generalization sample. No target information."""
from energyplan import GROUPS,modify,graph,audit,write_case,make,Path,json
SHAPES=[(3,6,127),(3,7,109),(4,7,127),(4,8,113),(4,10,97),
        (5,8,113),(5,10,89),(5,11,73),(6,10,89),(7,11,83)]
def build(label='starhold'):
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
                s=329853014+i*10000+z0*100+h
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
    for t in ('n','r','k'):
        print(t,min(v[t]for v in obj),max(v[t]for v in obj))
if __name__=="__main__":build()
