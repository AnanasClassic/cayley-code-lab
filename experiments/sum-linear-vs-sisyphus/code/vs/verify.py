"""Cross-check packaged data without rerunning a search."""
from collections import Counter,defaultdict
import csv,gzip,json,math,statistics
from pathlib import Path
from html.parser import HTMLParser
class HTML(HTMLParser):
    def __init__(self):
        super().__init__()
        self.starts=Counter()
        self.ends=Counter()
    def handle_starttag(self,tag,attrs):self.starts[tag]+=1
    def handle_endtag(self,tag):self.ends[tag]+=1
def load(k):
    return list(csv.DictReader(open(k+'.csv')))
def paircheck():
    tab=load('paired')
    times=load('targets')
    trials=load('trials')
    parser=HTML()
    page=Path('comparison.html').read_text()
    parser.feed(page)
    for k,n in [('svg',120),('details',20),('table',4)]:
        assert parser.starts[k]==parser.ends[k]==n
    assert 'nan' not in page.lower()
    assert len(trials)==720 and len(times)==240
    for mode in ('main','warm','historical'):
        horizon=600 if mode=='historical' else 5
        rows=[r for r in tab if r['series']==mode and int(r['t'])==horizon]
        assert len(rows)==120
        d=defaultdict(list)
        for r in rows:
            x,y=int(r['ours']),int(r['sisyphus'])
            d[r['id']].append(y-x)
            for method,w in [('SUM' if mode=='historical' else 'Linear',x),('Sisyphus',y)]:
                fn=f"{r['id']}_{r['seed']}_{method}.json.gz"
                folder='previous' if mode=='historical' else 'results'
                if mode=='warm' and Path('warm/results',fn).exists():folder='warm/results'
                with gzip.open(Path(folder,fn)) as inp:run=json.load(inp)
                assert run['events'][-1][1]==w and run['events'][-1][0]<=horizon
        assert len(d)==60 and all(len(v)==2 for v in d.values())
        print(mode,'matrix-level wins ties losses',sum(sum(v)>0 for v in d.values()),sum(sum(v)==0 for v in d.values()),sum(sum(v)<0 for v in d.values()))
        r=next(r for r in load('summary') if r['series']==mode and r['n']=='0' and int(r['t'])==horizon)
        assert int(r['wins'])==sum(float(a['ours'])<float(a['sisyphus']) for a in rows)
        pp=sum(100*(int(a['sisyphus'])-int(a['ours']))/int(a['n']) for a in rows)/120
        assert abs(pp-float(r['delta_pp']))<1e-9
        print(mode,'normalized gap',pp,'raw',sum(sum(v) for v in d.values())/120)
        if mode=='main':
            for seed in sorted(set(a['seed'] for a in rows)):
                v=[float(a['delta_pp']) for a in rows if a['seed']==seed]
                print(seed,statistics.mean(v),sum(x>0 for x in v))
    print('HTML and measurements verified')
if __name__=='__main__':paircheck()
