"""Replay m4riRW. Supply M4RI as an absolute binary path."""
from pathlib import Path
import json,os,subprocess,tempfile,time
for line in Path('results.jsonl').read_text().splitlines():
    c=json.loads(line)
    name=c['id']
    h=Path('H',name+'.txt').read_text().splitlines()
    entries=[f'{i} {j} 1' for i,row in enumerate(h,1) for j,b in enumerate(row,1) if b=='1']
    with tempfile.TemporaryDirectory() as t:
        Path(t,'H.mtx').write_text(f'%%MatrixMarket matrix coordinate integer general\n{len(h)} {c["n"]} {len(entries)}\n'+'\n'.join(entries)+'\n')
        start=time.monotonic()
        subprocess.run([os.environ['M4RI'],*c['args']],cwd=t,check=True,stdout=subprocess.DEVNULL)
        elapsed=time.monotonic()-start
        w,*ix=min(list(map(int,s.split())) for s in Path(t,'words.nz').read_text().splitlines() if s and not s.startswith('%'))
        assert len(set(ix))==len(ix)==w>0 and min(ix)>0 and max(ix)<=c['n'] and all(sum(int(row[j-1]) for j in ix)%2==0 for row in h)
        print(json.dumps(dict(id=name,weight=w,support=ix,seconds=elapsed)),flush=True)
