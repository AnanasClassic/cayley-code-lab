#!/usr/bin/env python3
"""Offline verification. Run with Python 3.10+ and assertions enabled."""
from pathlib import Path
import os,subprocess,shutil,tempfile,hashlib,sys,argparse,json,csv
root=Path(__file__).resolve().parent
def check_files():
    for line in (root/'SHA256SUMS').read_text().splitlines():
        sha,name=line.split("  ",1);v=root/name
        assert root in v.resolve().parents and hashlib.sha256(v.read_bytes()).hexdigest()==sha,name
def run():
    if not __debug__:raise SystemExit("Run without -O. The checks use assertions.")
    p=argparse.ArgumentParser()
    p.add_argument('--full',action='store_true',help='Compile and repeat both exhaustive searches for the two reported weights')
    p.add_argument('--small',action='store_true',help='Compile and compare the algorithm with all words of 180 short codes')
    p.add_argument('--panels',action='store_true',help='Recheck the 9120 synthetic runs and recompute the statistical tables (NumPy)')
    p.add_argument('--original',type=Path,help='Optional directory with the five published cert_*.json files')
    p.add_argument('--cxx',default=os.getenv('CXX','c++'))
    opt=p.parse_args()
    check_files()
    from kumardata import NAMES,generator,inputs
    import kumargroup,adjcheck,gapverify,blockstats,blockcheck,orbitcost
    if opt.original:
        for n,(m,u,sha) in NAMES.items():
            raw=(opt.original/f'cert_{n}_{m}_u{u}.json').read_bytes()
            assert hashlib.sha256(raw).hexdigest()==sha
            z=json.loads(raw);G,d=generator(n)
            assert G==[int(x,16)for x in z["rows"]]and d==z['claim_d']
    with tempfile.TemporaryDirectory()as tmp:
        tmp=Path(tmp)
        for f in ('inputs','logs','results'):shutil.copytree(root/f,tmp/f)
        for f in ('tables','build'):(tmp/f).mkdir()
        old=os.getcwd();os.chdir(tmp)
        try:
            inputs()
            if opt.full or opt.small:
                names=['blockwave','credit']
                if opt.full:names+=['spectrum','gapcheck','gapseries']
                for s in names:
                    subprocess.run([opt.cxx,'-std=c++17','-O3','-march=native',str(root/(s+'.cpp')),'-o','build/'+s],check=True)
            if opt.small:
                import creditcheck
                blockcheck.small()
                creditcheck.small('build/credit')
            if opt.full:
                for n,(m,u,_) in NAMES.items():
                    print("Re-enumerating",n,flush=True)
                    stem=f'inputs/kumar{n}'
                    def emit(tag,cmd,data=None):
                        q=subprocess.run(cmd,input=data,capture_output=True,check=True)
                        assert b'timeout'not in q.stdout
                        Path(f'logs/{tag}.log').write_bytes(q.stdout)
                    W=int(Path(stem+'.series').read_text().split()[2])
                    emit(f'gsi{n}-first',['build/blockwave',stem+'.txt','2','1','3','1','1','0','1234','3600','0'])
                    emit(f'spec{n}-step',['build/spectrum',stem+'.txt','2','1','3','1',str(m-1),'1',str(W),'3600','0'])
                    emit(f'gsi{n}-gap',['build/gapcheck'],Path(stem+'.base').read_bytes())
                    emit(f'spec{n}-gap',['build/gapseries'],Path(stem+'.series').read_bytes())
            gapverify.main()
            adjcheck.main()
            kumargroup.basic()
            kumargroup.extended()
            blockstats.analyze()
            orbitcost.audit()
            if opt.panels:
                import cisstats,creditstats
                cisstats.main()
                creditstats.main()
                for label in ('cisgrid','credit'):
                    for kind in ('primary','answers','runs','layers','comparisons','differences'):
                        path=Path('tables',label+'-'+kind+'.csv')
                        with open(path,newline='') as new,open(root/path,newline='') as base:
                            import math
                            for a,b in zip(csv.reader(new),csv.reader(base),strict=True):
                                for s,t in zip(a,b,strict=True):
                                    assert s==t or math.isclose(float(s),float(t),rel_tol=1e-10,abs_tol=1e-12),(path,s,t)
                print('PASS. Verified two synthetic panels with 9,120 timed runs.')
            for f in (root/'tables').glob('kumar-*.csv'):
                result=tmp/'tables'/f.name
                if f.name in ['kumar-times.csv','kumar-runs.csv','kumar-layers.csv']:continue
                with open(f,newline='')as f1,open(result,newline='')as f2:
                    assert list(csv.reader(f1))==list(csv.reader(f2)),f.name
            print('PASS. Verified five distance and count tables, second weights, orbit supports and eleven group orders.')
        finally:os.chdir(old)
if __name__=="__main__":run()
