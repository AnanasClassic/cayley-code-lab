"""Exploratory paired runs. Run inside the extracted benchmark archive."""
import json,os,subprocess,tempfile,time
from pathlib import Path
cases={c['id']:c for c in map(json.loads,Path('results.jsonl').read_text().splitlines())}
for name in ['BZ_23','H-100','H-102','H-111','H-206','H-208']:
    c=cases[name]
    h=Path('H',name+'.txt').read_text().splitlines()
    entries=[f'{i} {j} 1' for i,row in enumerate(h,1) for j,b in enumerate(row,1) if b=='1']
    for seed in range(1001,1011):
        for pairs in ([0,5] if seed%2 else [5,0]):
            with tempfile.TemporaryDirectory() as t:
                Path(t,'H.mtx').write_text(f'%%MatrixMarket matrix coordinate integer general\n{len(h)} {c["n"]} {len(entries)}\n'+'\n'.join(entries)+'\n')
                args=[a for a in c['args'] if not a.startswith(('seed=','pairs='))]+[f'seed={seed}',f'pairs={pairs}']
                start=time.monotonic()
                out=subprocess.check_output([os.environ['M4RI'],*args],cwd=t,text=True)
                elapsed=time.monotonic()-start
                w,*ix=min(list(map(int,s.split())) for s in Path(t,'words.nz').read_text().splitlines() if s and not s.startswith('%'))
                assert list(map(int,out.splitlines()[-1].split()))[1:]==[w,10000],out
                assert len(set(ix))==len(ix)==w>0 and min(ix)>0 and max(ix)<=c['n'] and all(sum(int(row[j-1]) for j in ix)%2==0 for row in h)
                print(json.dumps(dict(id=name,seed=seed,pairs=pairs,weight=w,support=ix,seconds=elapsed)),flush=True)
