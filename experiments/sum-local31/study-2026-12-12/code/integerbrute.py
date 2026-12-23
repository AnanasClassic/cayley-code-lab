"""Force the projection code path for exhaustive validation on small inputs.
Only routing thresholds change in build/forcedinteger.cpp. Never used for timings."""
from pathlib import Path
import tempfile,subprocess,random,collections,shutil
import panels as p,integeraudit as a
def make():
    s=Path("integer.cpp").read_text()
    for before,after in [('estimate<=600000','estimate<=0'),('frame.cost>threshold','frame.cost>threshold*1e40'),('duplicates>=max(2,n/20)','duplicates>n')]:
        assert s.count(before)==1;s=s.replace(before,after)
    Path('build/forcedinteger.cpp').write_text(s)
    g=shutil.which("clang++")or shutil.which("g++")
    subprocess.run([g,'-std=c++17','-O2','-I.','build/forcedinteger.cpp','-o','build/forcedinteger'],check=True)
def main():
    make()
    rng=random.Random(17866156)
    count=collections.Counter()
    with tempfile.TemporaryDirectory(dir='build')as tmp:
        path=Path(tmp)/'H'
        for i in range(312):
            if i%2:
                z=rng.randint(3,16)
                k=rng.randint(1,min(3,17//z));l=k+rng.randint(2,min(6,70//z))
                n=z*l;H=p.circulant(rng,l-k,l,z)
                modes=['overHist', 'overPrefix', 'overGate', 'overFull', 'pairGate', 'pairFull', 'prefixGate', 'prefixFull', 'cycGate', 'cycFull']
            else:
                k=rng.randint(8,16);n=rng.randint(2*k,4*k)
                H=p.random_rows(n,k,rng)
                modes=['overHist', 'overPrefix', 'overGate', 'overFull', 'pairGate', 'pairFull', 'prefixGate', 'prefixFull', 'cycGate', 'cycFull']
            if i%7==3:H.append((1<<n)-1)
            raw=p.rawtext(n,H)
            info=a.gen(raw)
            if not (1<=len(info[2])<=17):continue
            truth=a.brute(info[2]);path.write_bytes(raw)
            count['matrices']+=1;count['words']+=(1<<len(info[2]))-1
            for m in ['intArc', 'intPlain', 'intFinal', 'intRaw', 'intLevel', 'intFixed', 'intCheap', 'intNarrow', 'intWide']:
                cmd=['build/forcedinteger',str(path),m,str(102526),'3','0','7','1']
                r=subprocess.run(cmd,capture_output=True,text=True)
                if r.returncode:raise ValueError((cmd,r.stderr,raw))
                rec=a.parse(r.stdout)
                try:a.validate_case(info,rec,m,truth=truth,seconds=3)
                except BaseException:print(i,m,raw,r.stdout,flush=True);raise
                assert rec['status']=='exact' and truth[0]==rec['lower']
                count['tests']+=1
                for v in rec['windows']:
                    count['frames']+=1
                    if v['special']==7:
                        count['stairs']+=1;count['stairs_'+m]+=1
                    count['pins']+=len(v.get('pins',{}))
                    for y in v.get('band',{}).values():
                        count['bands']+=1
                        if y[0]>=0:count['bounded overlap']+=1
                        if y[1]>=0:count['two restrictions']+=1
    print(dict(count))
if __name__=='__main__':main()
