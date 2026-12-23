"""ACM Collected Algorithms 994. No patch to C sources. Pilot and timed adapter."""
import hashlib,sys,zipfile,os,subprocess,re,time,tempfile,random,json,math,statistics
from pathlib import Path
from prepare import random_data,digest
from coveraudit import gen
SHA='f08357bcbd9b48abd42107a7619b3e07d95986a492f7ce7a77567f03e4c46d72'
URL='https://calgo.acm.org/994.zip'
def build(dst):
    archive=Path('external-c/994.zip')
    if not archive.exists():
        archive.parent.mkdir(parents=True,exist_ok=True)
        subprocess.run(['curl','-fsSL','--retry','2',URL,'-o',str(archive)],check=True)
    assert digest(archive.read_bytes())==SHA
    src=dst/'calgosrc';src.mkdir(exist_ok=True,parents=True)
    with zipfile.ZipFile(archive)as f:
        for x in f.namelist():
            if x.startswith('994/Src/src/')and x.endswith(('.c','.h')):
                (src/Path(x).name).write_bytes(f.read(x))
    for variant in ('scalar','avx2'):
        (src/'config.h').write_text('' if variant=='scalar' else '#define USE_VECTORIZATION 1\n#define USE_AVX2 1\n')
        subprocess.run(['gcc','-O3','-march=native','-fopenmp','-I'+str(src),*map(str,sorted(src.glob('*.c'))),'-lm','-o',str(dst/('a994-'+variant))],check=True)
        print('ACM 994',variant,digest((dst/('a994-'+variant)).read_bytes()),flush=True)
def matrix(info):
    n,h,g,_=info
    return (f'{len(g)} {n}   matrix dimensions\n'+''.join(' '.join(f'{v:0{n}b}'[::-1])+'\n'for v in g)).encode()
def call(dst,folder,mode,G,seconds):
    _,variant,alg,stored,perms=mode.split('-')
    binary=(dst/('a994-'+variant)).resolve()
    (folder/'config.in').write_text(f'{alg}\n{stored}\n1\n{perms}\n0\n')
    (folder/'matrix.in').write_bytes(G)
    t=time.monotonic()
    try:
        p=subprocess.run([str(binary),'matrix.in'],cwd=folder,timeout=seconds,capture_output=True,text=True)
        wall=time.monotonic()-t
        match=re.search(r'Distance of input matrix:\s+(-?\d+)',p.stdout)
        if p.returncode or match is None:raise ValueError((mode,p.returncode,p.stdout[-600:],p.stderr[-600:]))
        return dict(status='exact' if wall<=seconds else 'timeout',d=int(match.group(1)),wall=wall,binary=digest(binary.read_bytes()),last=p.stdout[-240:],warnings=p.stderr[-190:])
    except subprocess.TimeoutExpired as e:
        wall=time.monotonic()-t
        return dict(status='timeout',d=0,wall=wall,binary=digest(binary.read_bytes()),last=(e.output or b'')[-190:].decode(errors='replace'))
def devset():
    return [(72,34),(80,40),(80,43),(83,34),(84,38),(84,49),(88,44),(90,39),(90,45),(92,44),(92,46),(95,47),(96,40),(96,48),(100,50),(104,52),(106,53),(112,56),(110,70),(112,82)]
def pilot(dst):
    rank=int(os.environ.get('SLURM_PROCID',0));tasks=int(os.getenv('SLURM_NTASKS',1))
    cases=list(enumerate(devset()))
    target=Path('results/acmdev');target.mkdir(parents=True,exist_ok=True)
    with tempfile.TemporaryDirectory(dir=dst)as tmp:
        folder=Path(tmp)
        for j,(n,k)in cases[rank::tasks]:
            raw=random_data(n,k,514496185+j);G=matrix(gen(raw))
            for rep in range(2):
                out=target/f'{j:02d}-{rep}.json'
                if out.exists():continue
                trials=[f'A-{variant}-{m}-{h}-10'for variant in ('scalar','avx2') for m,h in [(3,2),(4,2),(4,3),(4,4),(5,2),(5,3),(5,4)]]
                random.Random(1052+2*j+rep).shuffle(trials)
                r={m:call(dst,folder,m,G,1.3)for m in trials}
                ds={a['d'] for a in r.values()if a['status']=='exact'}
                assert len(ds)<=1,(j,ds)
                print(j,n,k,rep,ds,min((x['wall'],m)for m,x in r.items()),flush=True)
                out.write_text(json.dumps(dict(n=n,k=k,sha=digest(raw),results=r,seed=514496185+j)))
def analysis():
    v=[json.loads(p.read_bytes())for p in Path("results/acmdev").glob('*.json')]
    print(len(v))
    allm=[]
    for m in v[0]['results']:
        times=[min(x['results'][m]['wall'],1.3)for x in v]
        allm.append((round(statistics.geometric_mean(times),5),sum(u==1.3 for u in times),round(sum(times),4),m))
    print(*sorted(allm),sep='\n')
if __name__=='__main__':
    if len(sys.argv)<2:analysis()
    else:globals()[sys.argv[1]](Path(sys.argv[2]))

