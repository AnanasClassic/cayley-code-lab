"""Independent attribution sample. H and paired design only."""
from matchplan import *
def shape(i):
    n=[288,294,312,319,330,338,352,363,368,377,389,396,405,416,424,430,443,453,460,468,478,488,497,501][i]
    rate=[.325,.40,.47,.53,.61,.66][(i%6+2*(i//6))%6]
    return n,round(n*rate)
def instances():
    names=prepare('fair',271463811,DENSE,24,shape)
    data=json.load(open('fair.json'))
    assert len(names)==240 and min(x['r']for x in data)>=80
    return names
def z(m):
    assert m.startswith('m-')
    return 'z-'+m[2:]
def knobs():
    return [mat(g,b,14 if b==48 else 20,q,p,2) for g in (3,4)for b in(48,64)for q in(0,1)for p in(0,1)]
def choices():
    picks=json.loads(Path('tables/matchdev-winners.json').read_bytes())
    return dict(D=picks['0'],Q=picks['1'])
def swapped():
    p=choices()
    def alter(m,other):
        t=m.split('-');t[3]=other.split('-')[3]
        return '-'.join(t)
    return [alter(p['D'],p['Q']),alter(p['Q'],p['D'])]
def freeze():
    true=choices()
    matched=list(dict.fromkeys([S0,SP,SF,L0,LF,*true.values(),*swapped()]))
    ms=list(dict.fromkeys([SD,L,*matched,*map(z,matched),*knobs()]))
    names=[o['id']for o in json.load(open('fair.json'))]
    make('fair',names,[183571121,183571122,183571123],ms,3,7571591)
if __name__=='__main__':
    import sys
    if 'freeze'in sys.argv:freeze()
    else:instances()
