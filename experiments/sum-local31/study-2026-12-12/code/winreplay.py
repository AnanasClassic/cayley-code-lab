"""Run from the root of the extracted archive with unoptimized Python >=3.10."""
from pathlib import Path
import hashlib,shutil,tempfile,os,csv,subprocess,sys
def run(*a):
    print('+',*a,flush=True)
    subprocess.run(a,check=True)
if not __debug__:raise SystemExit('Python assertion checks must be enabled.')
for line in Path('SHA256SUMS').read_text().splitlines():
    want,name=line.split('  ',1)
    if hashlib.sha256(Path(name).read_bytes()).hexdigest()!=want:raise SystemExit('checksum mismatch: '+name)
print('Integrity OK')
os.environ.update(OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',MKL_NUM_THREADS='1')
cpp=next((x for x in (os.getenv('CXX'),shutil.which("clang++"),shutil.which("g++")) if x),None)
if not cpp:raise RuntimeError('Need a C++17 compiler.')
def compile(f,exe):
    run(cpp,'-std=c++17','-O3',f+'.cpp','-o','build/'+exe)
def same(file):
    rows=list(csv.DictReader(open(file)))
    ref=list(csv.DictReader(open('published/'+Path(file).name)))
    assert len(rows)==len(ref)
    for a,b in zip(rows,ref):
        assert a.keys()==b.keys()
        for k,x in a.items():
            if b[k]!=x:assert abs(float(x)-float(b[k]))<1e-6,(file,k,x,b[k])
    print('Matched',file,len(rows),'rows')
Path('tables').mkdir(exist_ok=True);Path('build').mkdir(exist_ok=True)
run(sys.executable,'wintest.py')
same('tables/windows-exact.csv')
run(sys.executable,'winresidual.py')
compile('signed_hist','signed_hist')
compile('integer','extend')
import integeraudit as app
for mode in ('intArc','arc','overFull'):
    case=Path('inputs/inthold00000.txt')
    p=subprocess.run(['build/extend',str(case),mode,'39124381','15','0','7','1'],check=True,capture_output=True,text=True)
    q=app.parse(p.stdout)
    app.validate_case(app.gen(case.read_bytes()),q,mode,seconds=15)
    assert q['status']=='exact'
    expected=next(int(r['reference']) for r in csv.DictReader(open('published/inthold-summary.csv'))if r['name']==case.stem)
    assert expected==q['d']
    print(mode,case.name,q['d'])
if '--full'in sys.argv:
    run(sys.executable,'integerbrute.py')
    run(sys.executable,'arcbrute.py')
    run(sys.executable,'intholdstats.py')
    for s in ('primary','intArc-work','arc-work','summary'):same('tables/inthold-'+s+'.csv')
print('PASS')
