from pathlib import Path
import subprocess,os,json,time,random,itertools,sys
from independent import check_input,completed
from probe import aff
from exact_run import digest
rules=[
'', '--w35-spd60','--w35-box-dual','--w35-coker60','--w35-rc-cascade','--w35-sib-fwd',
'--w35-orbit-parity','--w35-spd60 --w35-box-dual --w35-rc-cascade --w35-sib-fwd','--tier 2',
'--tier 1','--fractional 4','--repair-depth 14 --even-repairs 7','--w35-box-dual --w35-rc-cascade',
'--w35-box-dual --w35-sib-fwd','--w35-spd60 --w35-sib-fwd','--w35-box-dual --w35-coker60',
'--no-proposed-additions','--tier 0'
]
def run(w,tag,n=1,selected=None):
    base=Path('results',tag);base.mkdir(exist_ok=True,parents=True)
    rank,slots,cpu=aff()
    path,meta=check_input("K48")
    exe='build/qedist-cli'
    work=[(r,k)for r in range(n)for k in (range(len(rules)) if selected is None else selected)]
    random.Random(2315).shuffle(work)
    for rep,i in work[rank::slots]:
        p=base/f'{i}-{rep}.json'
        if p.exists():continue
        cmd=[exe,'certify',str(path),'--sector','z','--threads','1','--cutoff',str(w),'--protocol','w30-auto','--json',*rules[i].split()]
        start=time.monotonic()
        q=subprocess.run(cmd,capture_output=True,text=True,timeout=600)
        dt=time.monotonic()-start
        if q.returncode:print('unsupported',i,q.stderr[:100],flush=True);continue
        result=json.loads(q.stdout)
        completed(result,w,1,meta)
        obj=dict(cmd=cmd,wall=dt,cpu=cpu,job=os.getenv('SLURM_JOB_ID'),input=digest(path),binary=digest(exe),result=result)
        p.write_text(json.dumps(obj)+'\n')
        print(i,rep,round(dt,5),result['nodes'],rules[i],flush=True)
if __name__=="__main__":run(int(sys.argv[1]),sys.argv[2],int(sys.argv[3]),list(map(int,sys.argv[4:]))or None)
