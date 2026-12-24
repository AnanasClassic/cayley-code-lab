"""Independent enumeration by parity search rather than colored paths."""
import json,sys,subprocess,os,time,socket,csv
from pathlib import Path
from probe import aff
from exact_run import digest
from cover import frontier
from cofactors import shifts
from collections import Counter
base=Path('results/recount')
def grid():
    entries=json.loads(Path('qc/manifest.json').read_text())+[a for a in json.loads(Path('qc/extra.json').read_text())if a['name'].startswith("K3")]
    for a in sorted(entries,key=lambda r:-r['n']):
        l=a['n']//a['z'];name=a['name'];total={'K36':8,'K37':32,'K38':128}.get(name,1)
        for i in range(total):
            yield a,i,total,['build/allwords',f'qc/{name}.txt','3',str(a['prior']),'31','0',str(l),str(min(a['prior']+1,6)),str(i),str(total)]
def run():
    base.mkdir(exist_ok=True,parents=True)
    rank,n,cpus=aff()
    for a,i,total,cmd in list(grid())[rank::n]:
        name=a['name'];path=base/f'{name}-{i:03d}.json'
        assert digest(cmd[1])==a['sha256']
        if path.exists():continue
        t=time.monotonic();z=subprocess.run(cmd,capture_output=True,check=True,text=True,timeout=3200)
        wall=time.monotonic()-t
        assert z.stdout.splitlines()[-1].startswith('COMPLETE ')
        doc=dict(cmd=cmd,host=socket.gethostname(),cpu=cpus,job=os.getenv('SLURM_JOB_ID'),input=a['sha256'],output=z.stdout,binary=digest(cmd[0]),wall=wall)
        tmp=path.with_suffix('.partial');tmp.write_text(json.dumps(doc)+'\n');tmp.replace(path)
        print(name,i,total,round(wall,4),flush=True)
def verify():
    res={};orbits={}
    for source in ('cycles','kasai3'):
        for r in csv.DictReader(open(f'tables/{source}-orbits.csv')):
            x=tuple(int(i)-1 for i in r['support'].split());orbits.setdefault(r['name'],set()).add(x)
    for a,i,total,cmd in grid():
        name=a['name'];path=base/f'{name}-{i:03d}.json';z=a['z']
        if not i:
            if total>1:q=frontier(cmd[1],3,a['prior'],31,0,a['n']//z,6,total)
            words=set();count=0;nodes=0;wall=0;fr=0
            rows=[int(r[::-1],2)for r in Path(cmd[1]).read_bytes().splitlines()]
        v=json.loads(path.read_text())
        assert v['cmd']==cmd and digest(cmd[1])==v['input']==a['sha256']
        lines=v['output'].splitlines();p=lines[-1].split()
        assert p[:8]==['COMPLETE',str(a['prior']),'0',str(a['n']//z),'31',cmd[7],str(i),str(total)]
        if total>1:assert list(map(int,p[8:11]))==[q['front'],q['counts'][i],q['signatures'][i]]
        nodes+=int(p[-2]);wall+=v['wall'];fr+=int(p[9])
        for row in lines:
            b=row.split()
            if b[0]=='W':
                t=tuple(sorted(int(i)-1 for i in b[2:]))
                assert int(b[1])==len(t)==a['prior']==len(set(t))
                assert min(t)>=0 and max(t)<a['n'] and min(t)%z==0
                assert t not in words
                x=sum(1<<j for j in t)
                assert not any((x&h).bit_count()%2 for h in rows)
                words.add(t)
        if i==total-1:
            allwords=set().union(*(shifts(x,z)for x in orbits[name]))
            assert words=={x for x in allwords if min(x)%z==0},(name,len(words))
            if total>1:assert fr==q['front']
            res[name]=dict(name=name,n=a['n'],k=a['k'],d=a['prior'],A=len(allwords),orbits=len(orbits[name]),anchored=len(words),shards=total,frontier=fr,nodes=nodes,worker_s=wall)
            print(name,len(words),len(allwords),total,round(wall,4))
    with open('tables/recount.csv','w',newline='')as f:
        wr=csv.DictWriter(f,fieldnames=next(iter(res.values())));wr.writeheader();wr.writerows(res.values())
    print('independently matched',len(res),'complete sets',sum(x['A'] for x in res.values()),'words')
if __name__=="__main__":
    if 'run'in sys.argv:run()
    else:verify()
