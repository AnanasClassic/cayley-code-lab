"""Cross-check the patched serial SSE binary against exhaustive binary enumeration."""
import os,random,re,subprocess,tempfile
from pathlib import Path
rng=random.Random(347)
tests=0
for n in (31,32,33,63,64,65,115,127,128,129,130,150,233,256,257):
    for k in (7,11):
        rows=[(rng.getrandbits(n-k)<<k)|(1<<j) for j in range(k)]
        words=[0]
        for r in rows:words.extend([v^r for v in words])
        expected=min(w.bit_count() for w in words[1:])
        with tempfile.TemporaryDirectory() as t:
            Path(t,'config.in').write_text('5\n3\n1\n10\n0\n')
            g='\n'.join(' '.join(format(v,'0%db'%n)) for v in rows)
            Path(t,'g').write_text(f'{k} {n} matrix dimensions\n'+g+'\n')
            log=subprocess.check_output([os.environ['VECTOR'],'g'],cwd=t,text=True,timeout=30)
            actual=int(re.search(r'Distance of input matrix:\s*(\d+)',log)[1])
            if actual!=expected:raise ValueError((n,k,actual,expected))
            tests+=1
print(tests,'SSE results matched exhaustive enumeration')
