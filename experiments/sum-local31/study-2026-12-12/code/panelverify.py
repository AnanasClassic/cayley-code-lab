"""Recheck immutable inputs, witnesses, block design and derived results offline."""
from pathlib import Path
import math,sys,hashlib,subprocess,tempfile,os,csv,json,itertools
if not __debug__:raise SystemExit("run without -O")
def checksum(fname):
    cnt=0
    for line in Path(fname).read_text().splitlines():
        u,name=line.split("  ",1);cnt+=1
        assert hashlib.sha256(Path(name).read_bytes()).hexdigest()==u,name
    return cnt
print("Package SHA256 entries",checksum("SHA256SUMS"))
for f in sorted(Path('docs').glob('*.sha256')):print("Frozen protocol",f,checksum(f))
full="--full"in sys.argv
def floats(a,b):
    if a==b:return True
    try:return math.isclose(float(a),float(b),rel_tol=5.e-9,abs_tol=1.e-10)
    except ValueError:return False
def compare(path,actual):
    if path.read_bytes()==actual.read_bytes():return
    if path.suffix=='.json':
        assert json.loads(path.read_bytes())==json.loads(actual.read_bytes()),path
        return
    assert path.suffix=='.csv',path
    with path.open(newline='')as f,actual.open(newline='')as g:
        x,y=csv.reader(f),csv.reader(g)
        header=next(x)
        assert next(y)==header,path
        ignore=header.index('elapsed') if path.name.endswith('-companion.csv') else -1
        for i,(p,q)in enumerate(itertools.zip_longest(x,y),2):
            assert p and q and len(p)==len(q),(path,i)
            for j,(u,v)in enumerate(zip(p,q)):
                if j!=ignore:assert floats(u,v),(path,i,header[j],u,v)
def run(t,*args):
    p=subprocess.run([sys.executable,'-u',*args],cwd=t,env={**os.environ,'PYTHONDONTWRITEBYTECODE':'1','OPENBLAS_NUM_THREADS':'1','OMP_NUM_THREADS':'1'},stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True)
    if p.returncode:
        print(p.stdout[-3000:]);p.check_returncode()
    return p.stdout
def setup(t):
    t=Path(t)
    for f in [*Path('.').glob('*.py'),*Path('.').glob('*.json'),Path('inputs'),Path('results'),Path('logs')]:
        (t/f).symlink_to(f.resolve(),target_is_directory=f.is_dir())
    (t/'tables').mkdir();(t/'build').mkdir()
    return t
def analysis(labels,programs,extra):
    labels=labels.split()
    if not full:
        from panostats import load
        for l in labels:load(l)
        return
    with tempfile.TemporaryDirectory()as d:
        t=setup(d)
        for prog in programs.split():
            out=run(t,prog+'.py')
            print(prog,out.splitlines()[0]if out else 'ok',flush=True)
        for prog in extra.split():
            output=run(t,prog+'.py')
            ref=Path('logs/'+prog+'.log').read_text().strip().splitlines()
            rows=output.strip().splitlines()
            assert len(ref)==len(rows),(prog,len(ref),len(rows))
            for a,b in zip(rows,ref):
                if a!=b:assert all(floats(i,j)for i,j in itertools.zip_longest(a.split(),b.split(),fillvalue='')),(prog,a,b)
            print("Checked",prog)
        want=set(q.name for q in Path('tables').iterdir()if q.is_file())
        got={q.name for q in (t/'tables').iterdir()if q.is_file()}
        assert want==got,("missing",want-got,"new",got-want)
        for name in sorted(want):compare(Path("tables",name),t/'tables'/name)
        print("Recomputed",len(want),"tables and parameter files")

