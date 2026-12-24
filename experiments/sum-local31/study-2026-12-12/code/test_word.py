"""Black-box and independent enumerative checks for the public entry point."""
from word import Trial,check_word,from_indices,parse
from pathlib import Path
import tempfile,random,time,sys,json,subprocess
from itertools import product
def trial(s,seconds=1.,mode='prove',all_min=True,seed=431):
    t=Trial(s,seconds,seed,mode,all_min).solve()
    n,h=parse(s)
    if t['status']!='zero-code':
        x=from_indices(t['support'],n);check_word(x,h,n)
        assert x.bit_count()==t['upper']>=t['lower']>=1
    return t
def tests(full=False):
    rng=random.Random(31095)
    count=0
    for n in range(1,13):
        for m in range(1,15,2):
            s=''.join(f'{rng.getrandbits(n):0{n}b}\n' for _ in range(m))
            _,h=parse(s);v=[x.bit_count()for x in range(1,1<<n) if all((x&r).bit_count()%2==0 for r in h)]
            a=trial(s)
            if v:assert a['status']=='exact'and a['upper']==min(v)and a['multiplicity']==v.count(min(v))
            else:assert a['status']=='zero-code'
            count+=1
    for s in ('','0 0\n1','12','-11'):
        try:trial(s)
        except ValueError:pass
        else:raise AssertionError(s)
    a=trial('1'*1080+'\n')
    assert a['upper']==2 and a['multiplicity']==1080*1079//2
    a=trial('0'*603+'\n')
    assert a['upper']==1 and a['multiplicity']==603
    s=''.join(f'{i:08b}'[::-1]+' 'for i in [3])
    cols=[2*i+1 for i in range(32)]
    s=''.join(''.join(str((c>>j)&1)for c in cols)+'\n'for j in range(6))
    a=trial(s);assert a['upper']==4 and a['multiplicity']==1240
    n=1050
    s=''.join(''.join(str((v>>i)&1)for v in range(1,n+1))+'\n' for i in range(11))
    a=trial(s,.06,'python');assert a['upper']==3
    print(count,'small exact cases, 4 errors, empty kernels, repetitions and long inputs OK',flush=True)
    file=Path('examples/AJ_95.txt')
    if not file.exists():file=Path('inputs/AJ_95.txt')
    if file.exists() and Path('build/allwords').exists():
        with tempfile.TemporaryDirectory()as tmp:
            out=Path(tmp)/'word.json'
            subprocess.run([sys.executable,'word.py',str(file),'--all','--seconds','30','--output',str(out)],check=True)
            a=json.loads(out.read_bytes());assert a['status']=='exact' and a['multiplicity']==475 and a['upper']==24 and len(a['orbits'])==5
            z=subprocess.run([sys.executable,'word.py',str(file),'--verify',str(out)],capture_output=True,check=True)
            assert json.loads(z.stdout)['verified']
            a['support'][0]=0;out.write_text(json.dumps(a))
            z=subprocess.run([sys.executable,'word.py',str(file),'--verify',str(out)],capture_output=True)
            assert z.returncode!=0
            print('AJ_95 automatic recognition from dense input, exact count, witness and negative test OK')
    for f in ('inputs/dev003.txt','examples/dense.txt','qc/K48.txt','examples/K48.txt'):
        if Path(f).is_file():
            a=trial(Path(f).read_text(),.3,'auto',False)
            assert a['status']in ('bounds','exact')
            print(f,a['lower'],a['upper'],round(a['elapsed'],4))
    if full:
        import csv
        tested=[]
        for r in csv.DictReader(open('tables/cycles.csv')):
            name=r['name'];path=Path('inputs',name+'.txt')
            if not path.exists():
                import zipfile
                s=zipfile.ZipFile("source/benchmarks.zip").read('H/'+name+'.txt').decode()
            else:s=path.read_text()
            t=trial(s,30,'prove',True)
            assert t['upper']==t['lower']==int(r['d']) and t['multiplicity']==int(r['A']),(name,t)
            tested.append(dict(name=name,d=t['upper'],A=t['multiplicity'],elapsed=t['elapsed']))
        Path('tables/word-cli.json').write_text(json.dumps(tested,indent=2)+'\n')
        print(len(tested),'complete distances and multiplicities from the public input alone')
if __name__=="__main__":tests('--full'in sys.argv)
