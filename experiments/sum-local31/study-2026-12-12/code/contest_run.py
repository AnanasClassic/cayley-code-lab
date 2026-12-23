import launch as l
from portfolio import search,ARMS,exe
from pathlib import Path
import sys,json
def run(label):
    for v in json.load(open(label+'.json')):l.META[v['id']]=v
    saved=l.native
    def native(name,seed,m,seconds,rounds):
        if m.startswith('rw'):return saved(name,seed,m,seconds,rounds)
        assert not rounds
        path=Path("inputs",name+'.txt')
        build=Path('build')
        hashes={exe(t):l.digest(build/exe(t)) for t in (ARMS if m in ('race','degree','fifths')else [m])}
        a,c,wall=search(build,path,m,seed,seconds,l.clock())
        assert a and c['bases']>0
        c['programs']=hashes
        return a,c,wall
    l.native=native
    try:l.run(label)
    finally:l.native=saved
if __name__=="__main__":
    for arg in sys.argv[1:]:run(arg)
