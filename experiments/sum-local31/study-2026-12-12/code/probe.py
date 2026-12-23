from pathlib import Path
import json,time,subprocess,sys,random,socket,os
from exact_run import digest
def aff():
    rank=int(os.environ.get("SLURM_PROCID",0));n=int(os.environ.get("SLURM_NTASKS",1))
    cpus=sorted(os.sched_getaffinity(0)) if hasattr(os,"sched_getaffinity") else []
    if os.getenv("SLURM_JOB_ID"):
        if len(cpus)==n:
            os.sched_setaffinity(0,{cpus[rank]});cpus=sorted(os.sched_getaffinity(0))
        assert len(cpus)==1,cpus
    return rank,n,cpus
def main(label,exe):
    rank,n,cpus=aff()
    plans={
     'rate34':[(34,131072,8,64,[31]),(32,65536,8,16,[31])],
     'tight':[(28,5600,7,10,[*range(10),10,11,13,20,21,30,31,40,41,50,51,60,61,70,71,80,81,90,91]),(32,65536,8,7,[0,1,10,20,30,60]),(34,262144,8,8,[0,10])],
     'pack': [(26,1408,7,10,[*range(10),10,11,12,20,21,22,23,24,30,31,32,40,41,42,50,51,52,60,61,62,70,71,72]),(30,16384,8,7,[0,1,3,11,21,31,41,51,61])],
     'shrink': [(26,1536,7,9,[3,*range(7,22)]),(28,6144,7,6,[3,10,16,17,18,19,20,21]),(32,65536,8,7,[17,20,21])],
     'probe': [(26,2048,7,5,[0,1,2,3,4,6]),(28,6144,7,5,[0,3]),(30,16384,8,6,[3])],
    }
    dest=Path("results",label);dest.mkdir(exist_ok=True,parents=True)
    jobs=[];rnd=random.Random(301889)
    for cap,p,depth,nsub,rules in plans[label]:
        for idx in rnd.sample(range(p),nsub):
            for rule in rnd.sample(rules,len(rules)):
                jobs.append((cap,p,depth,idx,rule))
    jobs.sort(key=lambda j:-j[0])
    for cap,p,depth,i,rule in jobs[rank::n]:
        path=dest/f'{cap}-{i}-{rule}.json'
        if path.exists():continue
        cmd=[exe,'qc/K48.txt','4',str(cap),str(rule),'0','1',str(depth),str(i),str(p),'240']
        t=time.monotonic()
        q=subprocess.run(cmd,capture_output=True,text=True,timeout=260)
        w=time.monotonic()-t
        if q.returncode:print('interrupted',cmd,q.stderr,flush=True);continue
        v=q.stdout.splitlines()[-1].split()
        path.write_text(json.dumps(dict(cmd=cmd,output=q.stdout,wall=w,job=os.getenv('SLURM_JOB_ID'),rank=rank,cpu=cpus,host=socket.gethostname(),binary=digest(exe)))+'\n')
        print(cap,rule,i,p,v[-4],v[-2],round(w,4),round(w*p/3600,3),'h',flush=True)
if __name__=='__main__':main(*sys.argv[1:])
