"""Classical exclusions for the [512,256] benchmark. Preserve completed prefixes."""
from pathlib import Path
import json,time,os,sys,subprocess,hashlib
def digest(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def valid(a,w,t):
    assert a['code']=='ext042' and a['n']==512 and a['k']==256
    assert a['matrix_sha256']=='e1c03f652c94c95d80d06323f14b38776dbc7f64f82711334beb54998171a93c'
    assert a['kernel_even'] and a['effective_cutoff']==w==a['cutoff'] and a['protocol']=='w30-auto'
    assert a['sector']=='z' and a['coverage_scope']=='full' and a['cores']==t
    assert a['sectors_completed']==a['sectors_planned'] and a['sectors_completed']
    assert a['completed_frontier_tasks']==a['total_frontier_tasks']>0
    assert a['last_excluded_cutoff']==w and a['status']=='excluded' and a['witness']is None
def check_ck(a,p):
    ck=json.loads(p.read_bytes())
    assert ck[0]==1
    total=0;nodes=0
    for i,sector in enumerate(a['sectors_completed']):
        name=f'{i}:{sector}';label,tasks=ck[1][name]
        assert label[0]==name and set(map(int,tasks))==set(range(label[2]))
        key=label[4]
        assert key[:2]==[512,256] and key[4:8]==['w30-auto',a['cutoff'],a['cutoff'],None]
        total+=len(tasks)
        nodes+=sum(q['nodes']for q in tasks.values())+key[10]['seed_stats']['nodes']
    assert total==a['completed_frontier_tasks'] and nodes==a['nodes']
def run(w):
    nt=int(os.environ.get('SLURM_CPUS_PER_TASK','2'))
    cpus=sorted(os.sched_getaffinity(0)) if hasattr(os,'sched_getaffinity')else []
    if os.environ.get('SLURM_JOB_ID'):assert len(cpus)==nt
    p=Path('exact-data/ext042.json');h=Path('inputs/ext042.txt')
    obj=json.loads(p.read_bytes())
    rows=h.read_bytes().splitlines();assert len(rows)==256
    assert digest(h)==json.load(open('public69.json'))[42]['sha256']
    assert obj['hz']==[] and obj['cyclic_period']==64 and obj['hx']==[[i for i,y in enumerate(row)if y==49] for row in rows] and all(c.count(49)%2 for c in zip(*rows))
    path=Path(f"logs/ext042-{w}.json");ck=path.with_suffix('.ckpt')
    exe='build/qedist-cli'
    cmd=[exe,'certify',str(p),'--sector','z','--threads',str(nt),'--cutoff',str(w),'--protocol','w30-auto','--json','--timeout','32400','--heartbeat','180','--resume'if ck.is_file()else '--checkpoint',str(ck)]
    if path.exists():
        a=json.loads(path.read_bytes());valid(a,w,nt);check_ck(a,ck)
        print('ALREADY',w,a['nodes'],flush=True);return
    print('BEGIN',cmd,flush=True)
    t0=time.monotonic()
    q=subprocess.run(cmd,stdout=subprocess.PIPE,text=True)
    wall=time.monotonic()-t0
    a=json.loads(q.stdout);print(q.returncode,a['status'],a['nodes'],a.get('witness'),wall,flush=True)
    if q.returncode or a['status']!='excluded':
        path.with_suffix('.partial').write_text(q.stdout)
        raise RuntimeError("no exhaustive result")
    valid(a,w,nt);check_ck(a,ck)
    record=dict(cmd=cmd,host=os.uname().nodename,job=os.getenv('SLURM_JOB_ID'),cpu=cpus,wall=wall,threads=nt,binary=digest(exe),input=digest(p),h=digest(h),checkpoint=digest(ck))
    path.with_suffix('.meta').write_text(json.dumps(record)+'\n')
    path.write_text(q.stdout);print('DONE',w,a['nodes'],round(wall,4),flush=True)
if __name__=="__main__":
    for w in sys.argv[1:]:run(int(w))
