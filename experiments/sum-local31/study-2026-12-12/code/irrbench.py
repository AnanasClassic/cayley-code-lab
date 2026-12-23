"""Independent distance and spectrum runs. Front end sees H alone."""
from irrtest import decode
from pathlib import Path
import subprocess,os,json,time,sys,csv,random
from collections import Counter
from exact_run import digest
def period(h):
    rows=h.splitlines()
    g=Counter(rows);n=len(rows[0])
    for z in reversed(range(2,n+1)):
        if n%z:continue
        if Counter(b''.join(x[i+z-1:i+z]+x[i:i+z-1]for i in range(0,n,z))for x in rows)==g:return z
    return 1
def run(exe,path,raw,mode,order,seconds):
    start=time.monotonic();z=period(raw)
    logs=[];status='INCOMPLETE';total=0
    for cap in range(4,45,2):
        rem=seconds-(time.monotonic()-start)
        if rem<=0:break
        cmd=[exe,str(path),str(z),str(cap),str(mode),str(order),str(rem)]
        res=subprocess.run(cmd,capture_output=True,text=True)
        logs.append(dict(cap=cap,stdout=res.stdout,stderr=res.stderr,returncode=res.returncode))
        if res.returncode:
            if "time limit" in res.stderr:break
            raise ValueError((cmd,res.stderr))
        tag=res.stdout.splitlines()[-1].split()
        total+=int(tag[4])
        if tag[0]=='EXACT':status='EXACT';break
        assert tag[:2]==['LOWER',str(cap+1)]
    duration=time.monotonic()-start
    return dict(binary=digest(exe),input=digest(path),name=path.stem,mode=mode,order=order,period=z,seconds=seconds,wall=duration,visits=total,status=status,logs=logs,cpu=sorted(os.sched_getaffinity(0)) if hasattr(os,'sched_getaffinity')else [],job=os.environ.get('SLURM_JOB_ID'))
def audit(r,path,reference):
    raw=path.read_bytes()
    assert r['input']==digest(path) and r['name']==path.stem and r['period']==period(raw)
    last=0;sum_nodes=0;w=None;words=set()
    for i,x in enumerate(r['logs']):
        cap=x['cap'];assert cap==4+2*i
        if x['returncode']:
            assert 'time limit'in x['stderr']and i==len(r['logs'])-1
            continue
        d,b,t=decode(x['stdout'],raw,r['period']);sum_nodes+=t
        if b:
            assert last<d<=cap and i==len(r['logs'])-1
            w=d;words=b
        else:assert d==cap+1;last=cap
    assert (w is not None)==(r['status']=='EXACT')and sum_nodes==r['visits']
    ref=reference.get('ref')
    agree=bool(ref and w==ref['d']and len(words)==ref['count']) if ref else None
    return (dict(name=path.stem,file=reference['file'],family=reference['family'],n=reference['n'],k=reference['k'],period=r['period'],lower=w or last+1,d=w,A=len(words)if w else None,ref_d=ref['d']if ref else None,ref_A=ref['count']if ref else None,agree=agree,mode=r['mode'],order=r['order'],wall=r['wall'],visits=sum_nodes),words)
def dataset(label,group='ieee',mode=4,order=1,seconds=12.):
    folder=Path('results',label);folder.mkdir(exist_ok=True,parents=True)
    rank=int(os.environ.get("SLURM_PROCID",0));n=int(os.environ.get("SLURM_NTASKS",1))
    cpus=sorted(os.sched_getaffinity(0))if hasattr(os,'sched_getaffinity')else []
    if cpus and len(cpus)==n:os.sched_setaffinity(0,{cpus[rank]})
    if os.environ.get('SLURM_JOB_ID'):assert len(os.sched_getaffinity(0))==1
    entries=json.load(open("public69.json"))
    if group=='ieee':cases=[a for a in entries if a['ref']]
    elif group=='extras':cases=[a for a in entries if a['family']in('CCSDS','ITU','Tanner')]
    elif group=='mackay':cases=[a for a in entries if a['file'].startswith('M_') and max(map(int,a['col']))<=5]
    elif group=='all':cases=entries
    else:cases=[a for a in entries if a['id']in group.split(',')]
    random.Random(9384708).shuffle(cases)
    for a in cases[rank::n]:
        path=Path('inputs',a['id']+'.txt')
        target=folder/(a['id']+'.json')
        if not target.exists():
            r=run('build/irrexact',path,path.read_bytes(),int(mode),int(order),float(seconds))
            target.write_text(json.dumps(r)+'\n')
        r=json.loads(target.read_text())
        v,b=audit(r,path,a)
        print(v['name'],v['d'],v['A'],round(v['wall'],5),v['visits'],v['agree'],flush=True)
def summary(*labels):
    refs={v['id']:v for v in json.load(open('public69.json'))}
    data=[];seen={}
    for label in labels:
        n=0
        for p in sorted(Path('results',label).glob('*.json')):
            v,b=audit(json.loads(p.read_bytes()),Path('inputs',p.stem+'.txt'),refs[p.stem])
            if b and p.stem in seen:assert b==seen[p.stem]
            if b:seen[p.stem]=b
            v.update(label=label);data.append(v);n+=1
            if v['agree']==False:print(v)
        print(label,n,Counter(str(x['agree'])for x in data[-n:]),sum(x['wall']for x in data[-n:]))
    with open('tables/'+labels[0]+'-audit.csv','w',newline='')as f:
        w=csv.DictWriter(f,fieldnames=data[0]);w.writeheader();w.writerows(data)
if __name__=="__main__":
    if sys.argv[1]=='summary':summary(*sys.argv[2:])
    else:dataset(*sys.argv[1:])
