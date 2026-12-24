import os,time,sys,random,csv,math,statistics,subprocess,multiprocessing as mp,gzip
from panel import *
from time import monotonic as now
SEEDS=[151226091,151226127]
SEC=5
def verify(h,data,events):
    assert digest(data)==h['sha']
    rows=[int(r,2) for r in data.splitlines()]
    assert len(rows)==h['n']-h['k']
    best=h['n']+1;t=0
    assert events
    for stamp,w,pos in events:
        assert t<=stamp<=SEC and 0<w==len(pos)<best
        assert pos==sorted(set(pos)) and 1<=pos[0]<=pos[-1]<=h['n']
        x=sum(1<<(h['n']-j) for j in pos)
        assert not any((r&x).bit_count()%2 for r in rows)
        t=stamp;best=w
def work(lane,plan,barrier):
    import qecmethods as qm
    a=qm.side('warm.txt',7247,trials=2500)
    b=qm.side('warm.txt',7247,trials=2500,raw=True)
    assert a[0][-1][1]==b[0][-1][1] and a[1]['trials']==b[1]['trials']
    print('ready',lane,a[0][-1][1],flush=True)
    for wave,jobs in enumerate(plan):
        h,seed,method,target=jobs[lane]
        name=h['id'];path=Path('H',name)
        data=path.read_bytes()
        assert digest(data)==h['sha']
        barrier.wait(timeout=150)
        started=time.time()
        if method=='Linear':
            start=time.clock_gettime(time.CLOCK_MONOTONIC)
            lines=subprocess.check_output(['build/sum',path,'linear-0-15-4',str(seed),str(SEC),str(start)],text=True).splitlines()
            wall=time.clock_gettime(time.CLOCK_MONOTONIC)-start
            assert lines[-1].startswith('S ')
            info=dict(stats=lines[-1])
            events=[[float(v[1]),int(v[2]),list(map(int,v[3:]))] for s in lines if (v:=s.split())[0]=='W']
        else:
            events,info,wall=qm.side(path,seed,seconds=SEC,trials=8_000_000)
            assert info['trials']>0 and info['source']==qm.SHASH
        events=[e for e in events if e[0]<=SEC]
        verify(h,data,events)
        result=dict(h=h,seed=seed,method=method,target=target,wave=wave,lane=lane,wall=wall,started=started,events=events,info=info)
        with gzip.open(f'results/{name}_{seed}_{method}.json.gz','wt') as f:json.dump(result,f)
        if lane==0:print(wave+1,name,seed,method,events[-1][:2],wall,flush=True)
def main():
    for k in ('ROUNDS','VALIDATE'):os.environ.pop(k,None)
    assert not list(Path('results').glob('*.json.gz'))
    hist=list(csv.DictReader(open('historical.csv')))
    assert len(hist)==240
    hs=cases()
    Path('H').mkdir(exist_ok=True)
    Path('results').mkdir(exist_ok=True)
    for h in hs:
        p=Path('H',h['id'])
        if not p.exists():p.write_bytes(matrix(h))
        assert digest(p.read_bytes())==h['sha']
    Path('warm.txt').write_bytes(generate(('cal',600,200,986))[1])
    rng=random.Random(161221)
    plans=[]
    for j in range(2):
        rng.shuffle(hs)
        for i in range(0,60,2):
            wave=[]
            for h in hs[i:i+2]:
                others=[int(r['w2']) for r in hist if int(r['n'])==h['n'] and int(r['k'])==h['k'] and r['id']!=h['id']]
                assert len(others)==8
                target=math.ceil(statistics.median(others))
                for m in ['Linear','Sisyphus'][::1-2*j]:
                    wave.append((h,SEEDS[j],m,target))
            plans.append(wave)
    Path('schedule.json').write_text(json.dumps(plans))
    files=['compare.py','qecmethods.py','sum.cpp','sum_linear.hpp','sum8192.cpp','plan.md','schedule.json','historical.csv','panel.py','inputs.py','build.sh']
    Path('frozen.txt').write_text(''.join(f'{digest(Path(f).read_bytes())}  {f}\n' for f in files))
    ctx=mp.get_context('spawn')
    barrier=ctx.Barrier(4)
    workers=[ctx.Process(target=work,args=(i,plans,barrier)) for i in range(4)]
    for p in workers:p.start()
    for p in workers:p.join()
    assert all(p.exitcode==0 for p in workers)
if __name__=='__main__':main()
