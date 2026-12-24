"""Independent distance lower bound on K48 in a single classical sector."""
from pathlib import Path
import time,os,json,sys,subprocess,socket,hashlib
from exact_run import digest
from prepare import canonical

def check_input(name):
    h=Path(f"qc/{name}.txt");raw=h.read_bytes()
    path=Path(f'exact-data/{name}.json')
    info=json.loads(path.read_text())
    assert info['hz']==[]
    assert info['hx']==[[j for j,x in enumerate(r)if x==49] for r in raw.splitlines()]
    meta=next(d for d in json.loads(Path('qc/extra.json').read_text())if d['name']==name)
    assert digest(h)==meta['sha256']
    n,r,a=canonical(raw)
    assert info['n']==n==meta['n'] and n-r==meta['k'] and a==meta['rref']
    assert info['cyclic_period']==meta['z']
    return path,meta
def completed(v,w,threads,meta):
    assert v['code']==meta['name'] and v['n']==meta['n'] and v['k']==meta['k']
    assert v['sector']=='z' and v['sectors_completed']==['Z']
    assert v['coverage_scope']=='full' and v['result_method']=='search'
    assert v['status']=='excluded' and v['last_excluded_cutoff']==v['cutoff']==w
    assert v['completed_frontier_tasks']==v['total_frontier_tasks']>0
    assert v['cores']==threads and v['kernel_even'] and v['witness']is None
def run(label,name,cut,nt,*args):
    path,meta=check_input(name);w=int(cut);threads=int(nt)
    out=Path('results',label);out.mkdir(parents=True,exist_ok=True)
    file=out/(name+'-'+cut+'.json')
    exe='build/qedist-cli'
    proto=os.getenv('QRPROTOCOL','w30-auto')
    cmd=[exe,'certify',str(path),'--sector','z','--threads',nt,'--cutoff',cut,'--protocol',proto,'--heartbeat','90','--json',*args]
    cpus=sorted(os.sched_getaffinity(0)) if hasattr(os,"sched_getaffinity") else []
    if os.getenv('SLURM_JOB_ID'):assert len(cpus)==threads,cpus
    if file.exists():
        a=json.loads(file.read_text())
        assert a['cmd']==cmd
        completed(a['result'],w,threads,meta);return
    print(json.dumps(cmd),threads,cpus,flush=True)
    start=time.monotonic()
    p=subprocess.run(cmd,stdout=subprocess.PIPE,text=True)
    wall=time.monotonic()-start
    print(p.returncode,p.stdout[-1200:],flush=True)
    obj=json.loads(p.stdout)
    rec=dict(cmd=cmd,host=socket.gethostname(),job=os.getenv('SLURM_JOB_ID'),cpu=cpus,wall=wall,binary=digest(exe),input=digest(path),h=meta['sha256'],result=obj,returncode=p.returncode)
    if p.returncode!=0 or obj['status']!='excluded':
        file.with_suffix('.partial').write_text(json.dumps(rec,indent=2)+'\n')
        raise RuntimeError("no complete exclusion")
    completed(obj,w,threads,meta)
    file.write_text(json.dumps(rec,indent=2)+'\n')
    print(label,name,w,'full search',obj['nodes'],wall,flush=True)
if __name__=="__main__":run(*sys.argv[1:])
