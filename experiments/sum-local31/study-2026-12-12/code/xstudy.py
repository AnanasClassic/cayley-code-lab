"""Comparisons of systematic and longer coordinate projections."""
from distance import *
import exaudit
from xmake import OPTIONS
exaudit.MODES+=OPTIONS
import panels
def develop():
    base=json.load(open('distance.json'))
    prior=[x for i,x in enumerate(base)if i%30 in(1,4,8,11,12,15,18,20,24,26,27,29)]
    def scheme(i):
        n=[120,130,142,146,153,158][i%6]
        rate=[.50,.36,.61,.42,.55,.49][(i%6+3*(i//6))%6]
        return n,round(rate*n)
    fresh=panels.build('px',193528471,['dense','even','self-dual','circulant','qc-dense','planted','repeated'],12,scheme)
    methods='expanded expandedcold plain auto autocold uniform pb colex anchor classic optimal combined'.split()
    setup('projdev',prior+fresh,2.,2,methods,581205852)
def runproj(label):
    folder=Path('results',label)
    plan=json.loads((folder/'plan.json').read_text())
    rank=int(os.environ.get('SLURM_PROCID',0));nt=int(os.environ.get('SLURM_NTASKS',1))
    cpus=sorted(os.sched_getaffinity(0));assert len(cpus)==1
    base=Path(os.environ.get('DIRECT_EXE','build/direct'))
    ext=Path(os.environ.get('EXTEND_EXE','build/extend'))
    dst=ext.parent
    host=dict(cpu=cpus,host=socket.gethostname(),rank=rank,slurm=os.getenv('SLURM_JOB_ID'),
              binary=digest(base.read_bytes()),extra=digest(ext.read_bytes()))
    meta={a['id']:a for a in plan['cases']}
    sec=plan['seconds'];B=plan['B']
    with tempfile.TemporaryDirectory(dir=dst)as tmp:
        for j in range(rank,len(plan['groups']),nt):
            out=folder/f'{j:05d}.json.gz'
            if out.exists():
                assert json.loads(gzip.decompress(out.read_bytes()))['group']==plan['groups'][j]
                continue
            name,seed,methods=plan['groups'][j]
            a=meta[name]
            path=Path('inputs',name+'.txt')
            raw=path.read_bytes();assert digest(raw)==a['sha']
            info=gen(raw);G=calgo.matrix(info)
            assert info[0]==a['n']and len(info[2])==a['k']
            records={};summary=[];solved=set()
            for m in methods:
                if m.startswith('A-'):
                    row=calgo.call(dst,Path(tmp),m,G,sec)
                else:
                    assert digest(path.read_bytes())==a['sha']
                    method=m.removesuffix('cold')
                    enhanced=method in exaudit.MODES
                    binary=ext if enhanced else base
                    cmd=[str(binary),str(path),method,str(seed),str(sec)]
                    t=time.monotonic()
                    p=subprocess.run(cmd+[str(t),str(B),'0'if m.endswith('cold')else '1'],capture_output=True,timeout=sec+20,text=True)
                    wall=time.monotonic()-t
                    if p.returncode:raise ValueError((cmd,p.returncode,p.stderr[-500:],p.stdout[-500:]))
                    row=(exaudit.parse if enhanced else parse)(p.stdout);row.update(wall=wall)
                    (exaudit.validate_case if enhanced else audit)(info,row,method,seconds=sec)
                    assert row['events']
                if row['status']=='exact':
                    solved.add(row['d'])
                    if 'bch_t'in a['params']:assert row['d']>=2*a['params']['bch_t']+1
                records[m]=row
                summary.append((m,row['status'],row['d'],round(row['wall'],5)))
            assert len(solved)<=1,(name,seed,solved,summary)
            if solved:
                d=next(iter(solved))
                assert all(x['lower']<=d<=x['d']for x in records.values()if 'lower'in x)
            r=dict(**host,group=plan['groups'][j],records=records,gen=digest(G))
            tmpfile=out.with_suffix('.tmp')
            tmpfile.write_bytes(gzip.compress(json.dumps(r,separators=(',',':')).encode(),compresslevel=2,mtime=0));tmpfile.replace(out)
            print(j,name,seed,*summary,flush=True)
if __name__=='__main__':
    if len(sys.argv)==1:develop()
    else:runproj(sys.argv[1])
