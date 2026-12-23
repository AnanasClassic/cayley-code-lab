"""Matched end-to-end d-1 exclusion times. No witness is passed to the solvers."""
from irrbench import period
from exact_run import digest
from pathlib import Path
from statistics import median, geometric_mean
from collections import Counter,defaultdict
import json,csv,os,subprocess,sys,time,random,socket
CTRL=['qrP0','qrw30-auto','ix01','ix41','ix40']
def descriptors(a):
    f=Path('inputs',a['id']+'.txt');q=Path('exact-data',a['id']+'.json')
    data=f.read_bytes();z=period(data)
    obj=dict(schema='cssdist.code.v1',name=a['id'],n=a['n'],hx=[[i for i,y in enumerate(row)if y==49]for row in data.splitlines()],hz=[])
    if z!=1:obj['cyclic_period']=z
    if not q.exists():q.write_text(json.dumps(obj)+'\n')
    assert json.loads(q.read_text())==obj and digest(f)==a['sha256']
    return f,q,z
def design():
    cases=[a for a in json.load(open('public69.json')) if a['ref']]
    assert len(cases)==38
    random.Random(758621).shuffle(cases)
    return cases
def task(a,mode,rep):
    f,q,z=descriptors(a)
    cut=a['target']-1
    if mode.startswith('ix'):cmd=['build/irrexact',str(f),str(z),str(cut),mode[2],mode[3]]
    else:cmd=['build/qedist-cli','certify',str(q),'--sector','z','--threads','1','--cutoff',str(cut),'--protocol',mode[2:],'--json']
    return dict(case=a['id'],rep=rep,mode=mode,target=a['target'],raw=digest(f),descriptor=digest(q),cmd=cmd,limit=20.)
def validate(a,r):
    assert all(r[k]==v for k,v in task(a,r['mode'],r['rep']).items())
    if not r['done']:
        assert r['wall']>=r['limit'];return None
    assert r['status']==0 and 0<r['wall']<=r['limit']
    if r['mode'].startswith('ix'):
        t=r['out'].split()
        assert t[:4]==['LOWER',str(a['target']),'0','0']
        return int(t[4])
    v=json.loads(r['out']);assert v['code']==a['id'] and v['k']==a['k']
    assert v['status']=='excluded' and v['coverage_scope']=='full' and v['sector']=='z' and v['sectors_completed']==v['sectors_planned'] and v['sectors_completed']
    assert all(t=='Z' or t.startswith('Z-')for t in v['sectors_completed'])
    assert v['cores']==1 and v['last_excluded_cutoff']>=a['target']-1 and v['cutoff']==a['target']-1 and v['witness']is None
    return v['nodes']
def run(label):
    folder=Path("results",label);folder.mkdir(exist_ok=True,parents=True)
    rank=int(os.environ.get("SLURM_PROCID",0));n=int(os.environ.get("SLURM_NTASKS",1))
    cpus=sorted(os.sched_getaffinity(0)) if hasattr(os,"sched_getaffinity")else []
    if cpus and len(cpus)==n:
        os.sched_setaffinity(0,{cpus[rank]});cpus=sorted(os.sched_getaffinity(0))
    if os.getenv("SLURM_JOB_ID"):assert len(cpus)==1
    for a in design()[rank::n]:
        for rep in range(3):
            methods=CTRL[:];random.Random(f"{a['id']}-{rep}-45781").shuffle(methods)
            for mode in methods:
                f=folder/f"{a['id']}-{rep}-{mode}.json"
                if f.exists():validate(a,json.loads(f.read_text()));continue
                r=task(a,mode,rep);r.update(cpu=cpus,job=os.environ.get('SLURM_JOB_ID'),host=socket.gethostname(),binary=digest(r['cmd'][0]),rank=rank)
                start=time.monotonic()
                try:
                    p=subprocess.run(r['cmd'],text=True,capture_output=True,timeout=r['limit'])
                    dur=time.monotonic()-start
                    if p.returncode:raise ValueError((r,p.stderr[:600]))
                    r.update(wall=dur,status=p.returncode,out=p.stdout,done=dur<=r['limit'])
                except subprocess.TimeoutExpired:
                    r.update(wall=time.monotonic()-start,status=None,out=None,done=False)
                nodes=validate(a,r);f.write_text(json.dumps(r)+'\n')
                print(a['id'],rep,mode,nodes,round(r['wall'],5),r['done'],flush=True)
def write(file,data):
    with open('tables/'+file+'.csv','w',newline='')as f:
        out=csv.DictWriter(f,fieldnames=data[0]);out.writeheader();out.writerows(data)
def summary(label):
    name=Path("results",label)
    times=[];result=[];hashes=defaultdict(set)
    for a in design():
        same=set()
        row={'name':a['id'],'n':a['n'],'k':a['k'],'cutoff':a['target']-1}
        for mode in CTRL:
            t=[]
            for rep in range(3):
                r=json.loads((name/f"{a['id']}-{rep}-{mode}.json").read_bytes())
                assert (a['id'],mode,rep)==(r['case'],r['mode'],r['rep'])
                nt=validate(a,r)
                same.add((r['host'],tuple(r['cpu'])));hashes[r['cmd'][0]].add(r['binary'])
                assert len(r['cpu'])==1 and r['job'] if label=='stdzen' else True
                t.append(min(r['limit'],r['wall']))
                times.append(dict(name=a['id'],mode=mode,rep=rep,wall=r['wall'],capped=t[-1],done=r['done'],nodes=nt))
            row[mode]=median(t)
        assert len(same)==1
        result.append(row)
    assert all(len(q)==1 for q in hashes.values())
    write(label+'-runs',times);write(label+'-median',result);s=[]
    for group,rows in [('all',result),('d>=13',[r for r in result if r['cutoff']>=12])]:
        for mode in CTRL:
            other='qrw30-auto'
            vec=[r[mode]for r in rows];ref=[r[other]for r in rows]
            a=dict(group=group,mode=mode,n=len(vec),total=sum(vec),geomean=geometric_mean(vec),
                speed=geometric_mean(ref)/geometric_mean(vec),wins=sum(x<y for x,y in zip(vec,ref)),
                timeouts=sum((not q['done'])and q['mode']==mode and q['name']in [d['name']for d in rows] for q in times))
            s.append(a);print(group,mode,a['n'],round(a['total'],3),round(a['speed'],3),a['wins'],a['timeouts'])
    write(label+'-summary',s)
if __name__=="__main__":
    if sys.argv[1]=='prepare':
        for a in json.load(open('public69.json')):descriptors(a)
    elif sys.argv[1]=='summary':summary(sys.argv[2])
    else:run(sys.argv[1])
