from hidden import P,S,C,R,Q,A,U,H
import tempfile,subprocess,hashlib,sys
from pathlib import Path
import launch as l
from sparserun import inputs
from prepare import canonical
from recognize import parse,rref

def native(name,seed,m,seconds,rounds):
    assert not rounds and m in (R,Q,A,U,H)
    hidden=Path('inputs',name+'.txt')
    plain=Path('inputs',name+'-raw.txt')
    # Both files are read for all trials before timing. The solver gets exactly
    # one file. No metadata or clear representation is given to the reducer.
    raw=plain.read_bytes()
    assert hashlib.sha256(raw).hexdigest()==l.META[name]['raw_sha256']
    payload=hidden.read_bytes()
    binary={n:l.digest('build/'+n)for n in ('recover','tilted','wide')}
    counter=dict(hashes=binary)
    with tempfile.TemporaryDirectory()as d:
        use=plain if m==A else hidden
        recovered=Path(d)/'found.txt'
        t0=l.clock()
        ok=m==A
        if m in (R,Q,U):
            cmd=['build/recover',str(hidden),'r0' if m==Q else 'r1',str(seed),str(min(.4,seconds*.15)),str(t0),'96',str(recovered)]
            p=subprocess.run(cmd,capture_output=True,timeout=seconds+3,text=True,check=True)
            row=p.stdout.split()
            assert row[0]=='F'
            ok=row[1]=='1'
            if ok:use=recovered
            counter['recovery']=row
            counter['preprocess']=l.clock()-t0
        mode=C if m==U and ok else P if ok else S
        cmd=['build/tilted'if ok else 'build/wide',str(use),mode,str(seed),str(seconds),str(t0)]
        p=subprocess.run(cmd,capture_output=True,timeout=seconds+15,text=True,check=True)
        wall=l.clock()-t0
        events=l.parse(p.stdout)
        counter['solver']=mode
        for line in p.stdout.splitlines():
            x=line.split()
            if x[0]=='S':counter.update(zip('bases swaps checks inserts queries quick seen count1 count2 count4'.split(),map(int,x[1:-1])))
            if x[0]=='B':counter['moves']=list(map(int,x[1:]))
        if m in (R,Q,U) and ok:
            # Secondary independent audit, executed after timing; the C++
            # comparison of complete row spaces is in the decision path.
            nn,b=parse(recovered.read_text());n,a=parse(payload.decode())
            assert n==nn and rref(a)==rref(b)
            counter['exact_set']=set(recovered.read_bytes().splitlines())==set(raw.splitlines())
            counter['found_sha256']=l.digest(recovered)
        assert counter['bases']>0
        return events,counter,wall
if __name__=="__main__":
    inputs('hidden');l.native=native
    l.run('hidden')
