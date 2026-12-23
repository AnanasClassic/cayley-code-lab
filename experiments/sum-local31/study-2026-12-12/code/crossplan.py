"""Post hoc 2^3 factorial on the original 384 inputs, with replay of the original reference."""
from pano_plan import *
if __name__=='__main__':
    label='cross'
    Path(label+'.json').write_bytes(Path('pano.json').read_bytes())
    orig=json.load(open('results/pano/plan.json'))
    ms=['degree']+[u(d=d,s=5,a=1,struct=b) for d in (0,1)for b in range(4)]
    make(label,[v['id']for v in json.load(open(label+'.json'))],sorted({v[1]for v in orig['groups']}),ms,4,32021701)
