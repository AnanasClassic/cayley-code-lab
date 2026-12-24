"""Restartable independent K48 exclusions with complete, disjoint shard sets.
Any non-exclusion aborts the assertion path. A partial set carries no new bound.
This script never infers exhaustion from an elapsed-time or progress estimate.
"""
from pathlib import Path
import sys,os,time,socket,subprocess,random,json,hashlib
from independent import check_input,completed
from exact_run import digest
from make_exact import lifted
def atomic(path,x):
    tmp=path.with_suffix(path.suffix+'.new')
    tmp.write_text(json.dumps(x,indent=1)+'\n');tmp.replace(path)
def case():
    path,m=check_input('K48')
    conf=json.loads(Path('source/kasai.json').read_text())[-1]
    h=Path('qc/K48.txt')
    assert h.read_bytes()==lifted(conf['E'],conf['P'])
    rows=[int(r[::-1],2)for r in h.read_text().splitlines()]
    v=0
    for a in rows[:m['z']]:v^=a
    assert v==(1<<m['n'])-1
    return path,m
def valid(q,cut,i,total,m):
    v=q['result'];nt=int(q['cmd'][6])
    assert q['returncode']==0 and q['task']==[cut,i,total]
    assert q['input']==digest('exact-data/K48.json') and q['h']==m['sha256']
    assert v['matrix_sha256']=="2b863c7db217f23460fa8791571547ef9dcddf2205ee385947eba61574914e42"
    assert v['kernel_even'] and v.get('symmetry') and v['protocol']=='w30-auto'
    assert v['effective_cutoff']==cut and v['cutoff']==cut
    assert v['sector']=='z' and v['sectors_completed']==['Z']
    assert v['code']==m['name'] and v['n']==m['n'] and v['k']==m['k']
    assert v['cores']==nt and v['result_method']=='search'
    assert v['witness']is None and v['status']=='excluded' and v['last_excluded_cutoff']==cut
    assert v['completed_frontier_tasks']==v['total_frontier_tasks']>0
    if total==1:
        completed(v,cut,nt,m)
    else:
        assert v['coverage_scope']=='shard' and v['shard_index']==i and v['shard_total']==total
        assert v['shard_chain']==[[i,total]]
        assert q['cmd'][12:14]==['--shard',f'{i}/{total}']
def info(path,cut,i,total,rec):
    ck=json.loads(path.read_text())
    assert ck[0]==1 and list(ck[1])==['0:Z']
    label,tasks=ck[1]['0:Z'];v=rec['result']
    assert label[0]=='0:Z' and label[2]==v['total_frontier_tasks']
    assert set(map(int,tasks))==set(range(label[2]))
    key=label[4]
    assert key[:2]==[584,292] and key[4:7]==['w30-auto',cut,cut]
    if total!=1:assert key[7]==[i,total]
    assert key[10]['want_expand']
    seed=key[10]['seed_stats']
    nodes=sum(a['nodes'] for a in tasks.values())
    assert nodes+seed['nodes']==v['nodes'],(nodes,seed['nodes'],v['nodes'])
    return (label[1],label[2],key[2],key[3],key[8],key[9],hashlib.sha256(str(key[10]['w6_resolved']).encode()).hexdigest(),seed['nodes'],nodes)
def scope(tag):
    root=Path('results',tag);root.mkdir(exist_ok=True,parents=True)
    (root/'checkpoints').mkdir(exist_ok=True)
    work=Path('build','active-'+tag);work.mkdir(exist_ok=True)
    return root,work
def restart(tag):
    root,work=scope(tag)
    owner=os.environ.get('SLURM_JOB_ID','local')
    for lock in work.glob("*.claim"):
        if lock.read_text().split()[0]==owner:
            lock.rename(lock.with_suffix('.restarted-'+str(time.time_ns())))
def run(tag,w,total):
    f,m=case();root,work=scope(tag)
    job=os.getenv('SLURM_JOB_ID','local');rank=int(os.getenv('SLURM_PROCID','0'))
    cpus=sorted(os.sched_getaffinity(0)) if hasattr(os,"sched_getaffinity")else []
    nt=int(os.getenv("SLURM_CPUS_PER_TASK",'2'))
    if job!='local':
        task_count=int(os.environ.get('SLURM_NTASKS',1))
        if task_count>1 and len(cpus)==nt*task_count:
            os.sched_setaffinity(0,set(cpus[nt*rank:nt*(rank+1)]))
            cpus=sorted(os.sched_getaffinity(0))
        assert len(cpus)==nt,(cpus,nt)
    owner=work/f'worker-{job}-{rank}'
    owner.write_text(f'{job} {rank} {socket.gethostname()}\n')
    ids=list(range(total));random.Random(625033).shuffle(ids)
    exe='build/qedist-cli';binid=digest(exe)
    for i in ids:
        path=root/f'{i:04d}.json'
        if path.exists():valid(json.loads(path.read_bytes()),w,i,total,m);continue
        if (root/'STOP').exists():raise RuntimeError('unexpected outcome already recorded')
        try:os.link(owner,work/f'{i:04d}.claim')
        except FileExistsError:continue
        if path.exists():valid(json.loads(path.read_bytes()),w,i,total,m);continue
        ck=root/'checkpoints'/f'{i:04d}.ckpt'
        cmd=[exe,'certify',str(f),'--sector','z','--threads',str(nt),'--cutoff',str(w),'--protocol','w30-auto','--json']
        if total!=1:cmd+=['--shard',str(i)+'/'+str(total)]
        cmd+=['--timeout','66000','--heartbeat','240','--resume'if ck.is_file()else '--checkpoint',str(ck)]
        print('BEGIN',tag,i,total,job,rank,cmd[-2],cpus,flush=True)
        t0=time.time();t=time.monotonic()
        q=subprocess.run(cmd,capture_output=False,stdout=subprocess.PIPE,text=True)
        dt=time.monotonic()-t
        if q.returncode or not q.stdout.startswith('{'):
            print('INCOMPLETE',q.returncode,q.stdout[:1000],flush=True)
        v=json.loads(q.stdout)
        rec=dict(cmd=cmd,host=socket.gethostname(),job=job,cpu=cpus,wall=dt,started=t0,task=[w,i,total],binary=binid,input=digest(f),h=m['sha256'],result=v,returncode=q.returncode)
        if v['status']!='excluded':
            atomic(path.with_suffix('.partial'),rec)
            if v.get('witness')is not None:atomic(root/'STOP',rec)
            raise RuntimeError("no exhaustive result")
        valid(rec,w,i,total,m)
        info(ck,w,i,total,rec)
        rec['checkpoint_sha256']=digest(ck)
        atomic(path,rec)
        print('DONE',tag,i,v['nodes'],v['completed_frontier_tasks'],round(dt,2),flush=True)
def verify(tag,cutoff,total):
    f,meta=case();base=Path('results',tag)
    assert not (base/'STOP').exists()
    assert len(list(base.glob('*.json')))==total
    metrics=set();counts=[];jobs=set();bins=set();cpu=0;nodes=0;threads=set();times=[]
    for i in range(total):
        rec=json.loads((base/f'{i:04d}.json').read_bytes())
        valid(rec,cutoff,i,total,meta)
        ck=base/'checkpoints'/f'{i:04d}.ckpt'
        assert digest(ck)==rec['checkpoint_sha256']
        target,size,h,term,sig,pol,s,seed,count=info(ck,cutoff,i,total,rec)
        metrics.add((target,h,term,sig,pol,s,seed));counts.append(size);nodes+=count
        jobs.add(rec['job']);bins.add(rec['binary']);threads.add(rec['result']['cores'])
        cpu+=rec['wall']*rec['result']['cores'];times.append(rec['wall'])
    assert len(set(m[:3]+m[5:] for m in metrics))==1 and len(metrics)==total,('different global search metadata',len(metrics))
    assert len(bins)==1 and len(threads)==1
    # QEDist-RS 1.0 uses alternating left-to-right and right-to-left bands.
    q,tail=divmod(sum(counts),total)
    nominal=[q+int((i if q%2==0 else total-1-i)<tail) for i in range(total)]
    assert counts==nominal,(counts[:14],nominal[:14])
    summary=dict(label=tag,w=cutoff,lower=cutoff+2,shards=total,tasks=sum(counts),nodes_unique=nodes+seed,nodes_including_repeated_setup=nodes+seed*total,
             jobs=sorted(jobs),binaries=list(bins),threads=list(threads),worker_s=cpu,max_wall=max(times),h=meta['sha256'],input=digest(f))
    atomic(Path('tables',tag+'-audit.json'),summary)
    print(tag,'VERIFIED',cutoff,total,sum(counts),nodes+seed,round(cpu,4),flush=True)
if __name__=="__main__":
    op,tag=sys.argv[1:3]
    if op=='restart':restart(tag)
    elif op=='release':
        root,work=scope(tag)
        for job in sys.argv[3:]:
            assert job.isdigit()
            present=subprocess.check_output(['squeue','-h','-u',os.environ['USER'],'-o','%i'],text=True).split()
            if job in present:raise RuntimeError('still running '+job)
            for lock in work.glob("*.claim"):
                if lock.read_text().split()[0]!=job or (root/(lock.stem+'.json')).is_file():continue
                lock.rename(lock.with_suffix('.retired-'+job+'-'+str(time.time_ns())))
                print('release',job,lock.stem)
    elif op=='verify':verify(tag,*map(int,sys.argv[3:]))
    elif op=='run':run(tag,*map(int,sys.argv[3:]))
    else:raise ValueError(op)
