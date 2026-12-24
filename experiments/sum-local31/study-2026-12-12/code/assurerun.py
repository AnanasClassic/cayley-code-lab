from assureholdplan import *
from certify import driver
import socket,os,gzip,sys,time
from coverpairs import from_cells,miss2
from assure import chance
def main(label):
    D=Path('results',label);plan=json.loads((D/'plan.json').read_bytes());H={t['id']:t for t in json.load(open(label+'.json'))}
    exe=os.environ['BINDIR']+'/separate'
    b=hashlib.sha256(Path(exe).read_bytes()).hexdigest()
    rank=int(os.environ.get("SLURM_PROCID","0"));tasks=int(os.environ.get('SLURM_NTASKS',1))
    for j in range(rank,len(plan['groups']),tasks):
        dest=D/f'{j:05d}.json.gz'
        if dest.exists():continue
        h,s,order=plan['groups'][j];v=H[h];path=Path('inputs',h+'.txt')
        assert hashlib.sha256(path.read_bytes()).hexdigest()==v['sha256']
        q=dict(name=h,seed=s,binary=b,rank=rank,cpu=list(os.sched_getaffinity(0)),host=socket.gethostname(),job=os.environ.get('SLURM_JOB_ID','local'),rows=[])
        assert len(q['cpu'])==1
        for t in order:
            from_cells.cache_clear();chance.cache_clear();miss2.cache_clear()
            # Submit no ground truth to the driver. Only H, the requested
            # space, D, method, seed and limits are passed.
            row=driver(path,exe=exe,space=v['space'],D=v['D'],seed=s,extra=True,show=False,seconds=plan['seconds'],
                         limit=plan['limit'],alpha=Fraction(plan['alpha']),stake=Fraction(plan['stake']),**plan['arms'][t])
            row['tag']=t
            q['rows'].append(row)
        tmp=dest.with_suffix('.tmp'+str(os.getpid()))
        tmp.write_bytes(gzip.compress(json.dumps(q,separators=(',',':')).encode(),compresslevel=3,mtime=0));tmp.replace(dest)
        print(j,h,s,*(f"{r['tag']}={r['projections']}/{int(r['reached'])}/{r['wall']:.4f}" for r in q['rows']),flush=True)
if __name__=="__main__":main(sys.argv[1])
