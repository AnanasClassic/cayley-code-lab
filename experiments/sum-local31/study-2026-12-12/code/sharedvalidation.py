"""Reproduce the tables and audit proofs with a separate enumeration engine."""
import os
for z in ('OMP_NUM_THREADS','MKL_NUM_THREADS','OPENBLAS_NUM_THREADS','VECLIB_MAXIMUM_THREADS'):
    os.environ[z]='1'
from pathlib import Path
import tempfile,hashlib,subprocess,sys,json,csv,math,collections
if not __debug__:raise SystemExit('Please run without Python -O.')
if '--help'in sys.argv:
    print('python3 verify.py [--full] [--replay]\n--full separately excludes every smaller weight\n--replay repeats all 8640 pilot-panel solves without timing comparisons')
    sys.exit(0)

def same(A,B):
    a=Path(A);b=Path(B)
    if a.read_bytes()==b.read_bytes():return
    with a.open()as f:x=list(csv.reader(f))
    with b.open()as f:y=list(csv.reader(f))
    assert len(x)==len(y),(A,B,len(x),len(y))
    for u,v in zip(x,y):
        assert len(u)==len(v)
        for k,r,s in zip(x[0],u,v):
            if r==s:continue
            if 'time'in k or k in ('lo','hi','delta','p','adjusted','work','value','other','setup','kernel','listed','wall','weight','exact','stored','byclock','lower','median_ms'):
                assert math.isclose(float(r),float(s),rel_tol=1e-10,abs_tol=1e-10),(k,r,s)
            else:raise ValueError((A,B,k,r,s))
def run(*a,quiet=False):
    if quiet:return subprocess.check_output([sys.executable,*a],text=True)
    subprocess.run([sys.executable,*a],check=True)
def compile_app(root,app):
    exe=root/app
    subprocess.run([os.environ.get('CXX','c++'),'-std=c++17','-O3',app+'.cpp','-o',exe],check=True)
    return exe

def check_refs():
    import directcert as dc
    A=dc.read('tables/verified-ref.csv')
    v={x['name']:x for x in A};assert len(v)==len(A)==288
    for p,s in dc.tasks():
        row=v[p['name']]
        assert all(str(t)==row[k]for k,t in p.items()) and int(row['probes'])>=0
    assert sum(int(x['generated'])for x in A)==3370140226
    counts=collections.Counter()
    for x in dc.read('tables/packhold-runs.csv'):
        w=int(v[x['name']]['d'])
        assert int(x['lower'])<=w<=int(x['weight'])
        if w==int(x['weight']):counts[x['method']]+=1
    assert counts==dict(shared=707,radius=669,**{'two-radius':666},joint=682,extra=725,estimate=725,reverse=581,random=542,cyclic=688,none=267)
    print('Reconstructed independent verification tasks for 288 inputs. Hits',counts,flush=True)
def replay(engine):
    from packholdplan import plan
    from packholdrun import group
    H,p=plan();R={x['id']:x for x in H}
    import gzip
    for i,(name,key,order)in enumerate(p['groups']):
        old=json.load(gzip.open(f'results/packhold/{i:05d}.json.gz'))['rows']
        new=group(R[name],key,order,engine)
        assert len(old)==len(new)==10
        for x,y in zip(old,new):
            for f in ('method','weight','lower','support','groups','chosen','listed','stored','power','stop','row_bound'):
                assert x[f]==y[f],(i,name,x['method'],f)
            assert [[a,c,s]for a,_,c,s in x['events']]==[[a,c,s]for a,_,c,s in y['events']]
        if i%48==47:print('Solver replay',i+1,flush=True)
def main():
    for path in ('SHA256SUMS','docs/PACKHOLD.sha256'):
        for line in Path(path).read_text().splitlines():
            h,n=line.split('  ',1)
            assert hashlib.sha256(Path(n).read_bytes()).hexdigest()==h,n
    print('All checksums OK',flush=True)
    with tempfile.TemporaryDirectory()as q:
        root=Path(q);engine=compile_app(root,'packmeet')
        assert run('packcheck.py',engine,quiet=True)==Path('logs/packcheck.log').read_text()
        print('Exhaustive small cases and optimization checks OK',flush=True)
        a=json.loads(run('packmeet.py','inputs/pass-340.mtx','--strategy','basis-rank','--validate','--exe',engine,quiet=True))
        assert a['lower']==a['weight']==6
        print('Example 340, distance',a['weight'],'support',a['support'],flush=True)
        run('packholdstats.py',root)
        for p in root.glob('packhold-*.csv'):same(p,Path('tables',p.name))
        check_refs()
        if '--full'in sys.argv:
            tier=compile_app(root,'tiermeet')
            run('tiercheck.py',tier)
            run('tierref.py',tier,root/'tier-ref.csv',quiet=True)
            same('tables/tier-ref.csv',root/'tier-ref.csv')
            print('All additional 27 certificates reproduced',flush=True)
            independent=compile_app(root,'independent')
            run('directcert.py','run',independent,root/'verified-ref.csv',quiet=True)
            same('tables/verified-ref.csv',root/'verified-ref.csv')
            print('Independent exhaustive exclusions OK for 288 matrices',flush=True)
        if '--replay'in sys.argv:replay(engine)
    print('PASS')
if __name__=='__main__':main()
