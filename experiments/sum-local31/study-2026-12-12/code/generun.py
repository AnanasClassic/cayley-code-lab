"""Adapter for the additional sparse-matrix experiment. The frozen dense runner is unchanged."""
import json,sys,os,subprocess
from pathlib import Path
import launch as l
def inputs(file):
    for v in json.loads(Path(file+'.json').read_text()):l.META[v['id']]=v
def main(label,group=None):
    if not group:group=label
    inputs(group)
    saved=l.native
    def native(name,seed,m,seconds,rounds):
        if m.startswith('rw'):return saved(name,seed,m,seconds,rounds)
        file=Path('inputs',name+'.txt')
        a='build/wide'
        if m.startswith('t'):a='build/tilted'
        elif m.startswith('b'):a='build/bias'
        elif m.startswith('m'):a='build/mixbig'
        elif m.startswith('l'):a='build/lanes'
        elif m.startswith('u'):a='build/unified'
        elif m.startswith('g'):a='build/reservoir'
        elif m.startswith('x'):a='build/temper'
        elif m.startswith('p'):a='build/pivotal'
        elif m.startswith('j'):a='build/joint'
        elif m.startswith('v'):a='build/value'
        elif m.startswith('i'):a='build/impulse'
        elif m.startswith('n'):a='build/netwalk'
        a=a.replace('build/',os.getenv('BINDIR','build')+'/')
        binary=l.digest(a)
        start=l.clock()
        cmd=[a,str(file),m,str(seed),str(seconds),str(start)]
        if rounds:cmd.append(str(rounds))
        p=subprocess.run(cmd,capture_output=True,timeout=seconds+15,text=True)
        wall=l.clock()-start
        if p.returncode:raise ValueError((cmd,p.returncode,p.stderr[-500:],p.stdout[-500:]))
        events=l.parse(p.stdout)
        counts=dict(binary=binary)
        for ln in p.stdout.splitlines():
            x=ln.split()
            if x[0]=='S':counts.update(zip('bases swaps checks inserts queries quick seen count1 count2 count4'.split(),map(int,x[1:-1])))
            if x[0]=='B':counts['moves']=list(map(int,x[1:]))
            if x[0] in ('T','F','M','U'):counts.setdefault('record',[]).append(x)
        assert counts['bases']>0
        return events,counts,wall
    l.native=native
    l.run(label)
if __name__=="__main__":main(*sys.argv[1:])
