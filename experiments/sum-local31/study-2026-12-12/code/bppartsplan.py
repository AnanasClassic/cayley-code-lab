"""Split the same BP-OSD draws by trial number. No outcome-dependent stopping."""
from pathlib import Path
import math,json,collections
from web171plan import freeze
from prepare import digest
def tasks():
    V=json.loads(Path('ghcheck/benchmarks.json').read_bytes());L=[]
    for h in V:
        old=float(h['local']['BP-100']['seconds'])
        count=next((k for k in (1,2,4,5,8,10,16,20,25,40,50,80,100,125,200)if old*100/k<=350),200)
        step=10000//count
        assert step*count==10000
        for offset in range(0,10000,step):
            L.append([h['id'],offset,step,old*step/100])
    L.sort(key=lambda t:(-t[-1],t[1],t[0]))
    assert len({x[0]for x in L})==171 and sum(x[2]for x in L)==1710000
    return L
if __name__=='__main__':
    a=tasks()
    print('chunks',len(a),collections.Counter(x[2]for x in a),sum(x[3]for x in a)/3600)
    print(freeze(Path('results/bpparts/plan.json'),dict(groups=a,seed=347,source=digest(Path('ghcheck/benchmarks.zip').read_bytes()))))
    for k in (8,12,16,20,24,32):
        price=[sum(x[3]for x in a[j::k])/3600 for j in range(k)]
        print(k,min(price),max(price))
