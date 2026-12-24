import random,subprocess,csv,sys,time,platform
from panel import *
R=ROOT/'results'
R.mkdir(exist_ok=True)
Hs=ROOT/'H'
Hs.mkdir(exist_ok=True)
cases0=cases()
for h in cases0:
    f=Hs/h['id']
    if not f.exists():f.write_bytes(matrix(h))
    assert digest(f.read_bytes())==h['sha']
(R/'matrix-sha256.txt').write_text(''.join(f"{h['id']} {h['sha']}\n" for h in cases0))
rng=random.Random(161226)
jobs=[]
for h in cases0:
    k=h['k']
    rounds=min(2000,round(120000/(0.00029*k*k+0.07*k)))
    extra=max(12,round(0.30*rounds))
    order=rng.randrange(2)
    for j,seed in enumerate([151226091,151226127]):
        jobs.append([h['id'],seed,rounds,extra,order^j])
rng.shuffle(jobs)
plan=[]
for name,seed,rounds,extra,order in jobs:
    for rep in range(2):
        for pos in range(2):
            plan.append([name,seed,rounds,extra,rep,pos,['sum','linear'][order^rep^pos]])
keys='matrix seed rounds extra rep pos method'.split()
fields='n k width slots active allocated bases swaps checks inserts queries initial best postbest extracount init core total cpu sweep common hstorage'.split()
def csvout(path,data):
    with path.open('w') as f:csv.writer(f).writerows(data)
out=R/'raw.csv'
if out.exists():raise ValueError('Use a separate copy without results/raw.csv for each run')
csvout(R/'schedule.csv',[keys]+plan)
paths=[p for p in ROOT.iterdir() if p.suffix in ['.cpp','.hpp','.json','.py','.sh','.md']]+[R/'schedule.csv',R/'matrix-sha256.txt',ROOT/'build/bench']
(R/'frozen.txt').write_text(''.join(f'{digest(p.read_bytes())}  {p.relative_to(ROOT)}\n' for p in sorted(paths)))
(R/'host.txt').write_text(platform.platform()+' '+platform.machine()+'\n'+subprocess.check_output(['c++','--version'],text=True))
start=time.monotonic()
with out.open('w') as f,(R/'records.txt').open('w') as rec:
    writer=csv.writer(f)
    writer.writerow(keys+fields)
    for i,job in enumerate(plan):
        name,seed,rounds,extra,rep,pos,method=job
        lines=subprocess.check_output(['build/bench',Hs/name,method,str(seed),str(rounds),str(extra)],text=True).splitlines()
        assert lines[-1].startswith('B ')
        vals=lines[-1].split()[1:]
        assert len(vals)==len(fields)
        if i%4==0:
            expect=vals[:3]+vals[6:15]
            print(name,seed,file=rec)
            print(*lines[:-1],sep='\n',file=rec)
        assert expect==vals[:3]+vals[6:15],(job,expect,vals)
        writer.writerow(job+vals);f.flush()
        if i%4==3:print(i+1,name,round(time.monotonic()-start,1),flush=True)
