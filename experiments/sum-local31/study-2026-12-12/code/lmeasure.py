from layeraudit import *
from covergrid import random_data
from pathlib import Path
import tempfile,subprocess,csv,json,math,statistics
root=Path('tables')
def tabulate():
    d=[x for x in csv.DictReader(open(root/'layer-grid.csv'))]
    for lo,hi in [(0,1.1),(.3,.4),(.4,.5),(.5,.6),(.6,.7),(.7,.82)]:
        a=[u for u in d if lo<=int(u['k'])/int(u['n'])<hi]
        if not a:continue
        obs=[int(x['optimal'])/int(x['combined'])for x in a]
        print(lo,len(a),sum(v>1 for v in obs),sum(v>2 for v in obs),round(statistics.geometric_mean(obs),3),round(max(obs),3),round(statistics.median(1e3*float(x['time'])for x in a),3),collections.Counter(x['kind']for x in a))
def run():
    data=json.load(open('results/grid/plan.json'))['cases']
    with tempfile.TemporaryDirectory(dir='..')as temp,open(root/'layer-grid.csv','w')as dst:
        f=Path(temp)/'sample.txt';writer=None
        for v in data:
            raw=random_data(v['n'],v['k'],v['source'])
            f.write_bytes(raw)
            info=gen(raw)
            out={j:v[j] for j in ('id','n','k','w')}
            for mode in ('optimal','combined'):
                p=subprocess.check_output(['build/layer',str(f),mode,str(v['w']),'7','8','0','2136621','plan'],text=True)
                r=parse(p)
                assert r['status']=='plan'
                audit(info,r,mode,seconds=8)
                out[mode]=r['cost']
            x=r['plans'][0]
            out.update(time=r['inside'],kind=x['kind'],b=x['b'],nchecks=sum(bool(y)for y in x['dual']),pool=x['pool'],samples=x['samples'],packs=x['packs'])
            if writer is None:writer=csv.DictWriter(dst,fieldnames=out.keys());writer.writeheader()
            writer.writerow(out)
    tabulate()
if __name__=='__main__':run()if len(sys.argv)==1 else tabulate()
