from pathlib import Path
import json,csv,subprocess,sys,os,time,socket
from probe import aff
from exact_run import digest

def labels():
    a=list(csv.DictReader(open('tables/K48-words.csv')))
    a=[d for d in a if d['label'] in ('Kasai','k48','kplus')]
    assert len(a)==6
    f=Path("tables/diagnostic-words.txt")
    with f.open('w')as dst:
        for d in a:
            for t in range(73):
                print(*sorted((int(i)-1)//73*73+(int(i)-1+t)%73+1 for i in d['block1'].split()),file=dst)
    print(digest(f))
def plan():
    return [(0,0)]+[(b,c) for c in [0,1,2,3,4,5] for b in [10,25,50,100]]
def run(tag='tilt',bound=200000):
    rank,n,cpu=aff()
    dest=Path('results',tag);dest.mkdir(exist_ok=True,parents=True)
    jobs=[(i,r)for r in range(3)for i in range(len(plan()))]
    H=Path("qc/K48.txt");path=Path('tables/diagnostic-words.txt')
    words=[int(h[::-1],2)for h in H.read_bytes().splitlines()]
    for idx,repeat in jobs[rank::n]:
        file=dest/f'{idx:02d}-{repeat}.json'
        if file.exists():continue
        b,c=plan()[idx];seed=8183500+repeat
        m=f'bd-{b}-{c}-6-14-11-46-2048'
        q=subprocess.run(['build/diagnostic',str(H),m,str(seed),'240','0',str(path),str(bound),'3'],capture_output=True,check=True,text=True,timeout=240)
        by_orbit=[[0]*65 for _ in range(6)]
        records=q.stdout.splitlines();assert len(records)==440
        steps,num,tried,ok=map(int,records[0].split()[1:5]);assert steps==bound
        for line in records[2:]:
            v=line.split()
            h=int(v[1])//73
            for j,u in enumerate(v[2:]):by_orbit[h][j]+=int(u)
        assert all(sum(a)==num*73 for a in by_orbit)
        cnt=list(map(int,records[1].split()[1:]))
        assert not cnt[0] and sum(cnt)==292*num
        start=time.clock_gettime(time.CLOCK_MONOTONIC)
        s=subprocess.run(['build/bias',str(H),m,str(seed),'5',str(start)],capture_output=True,check=True,text=True,timeout=15)
        wall=time.clock_gettime(time.CLOCK_MONOTONIC)-start
        rows=s.stdout.splitlines()
        for row in rows:
            v=row.split()
            if v[0]!='W':continue
            u=sum(1<<(int(j)-1) for j in v[3:]);assert u.bit_count()==int(v[2])>0 and all(not (x&u).bit_count()%2 for x in words)
        bases=int(next(row.split()[1]for row in rows if row.startswith('S ')))
        file.write_text(json.dumps(dict(idx=idx,method=m,seed=seed,repeat=repeat,b=b,c=c,hist=by_orbit,steps=steps,num=num,attempts=tried,accept=ok,deg=cnt,wall=wall,elapsed=5,output=s.stdout,bases=bases,input=digest(H),binary=digest('build/bias'),diagnostic=digest('build/diagnostic'),ref=digest(path),host=socket.gethostname(),job=os.getenv('SLURM_JOB_ID'),cpu=cpu))+'\n')
        print(m,repeat,round(ok/tried,3),cnt[1]//num,sum(sum(a[:10])for a in by_orbit),bases,flush=True)
def summary(tag='tilt'):
    rows=[]
    for i,(b,c) in enumerate(plan()):
        data=[json.loads(p.read_bytes()) for p in Path('results',tag).glob(f'{i:02d}-*.json')]
        if len(data)<3:continue
        def frac(start,end,d):
            return sum(sum(x[:d+1])for q in data for x in q['hist'][start:end])/(73*(end-start)*sum(q['num'] for q in data))
        speed=sum(q['bases']for q in data)/sum(q['wall']for q in data)
        row=dict(mode=data[0]['method'],b=b,c=c,speed=speed,accept=sum(q['accept']for q in data)/sum(q['attempts']for q in data),thin=sum(q['deg'][1]for q in data)/sum(q['num']for q in data))
        for d in [4,6,8,9,10,12]:
            row[f'train{d}']=frac(0,2,d)*speed
            row[f'test{d}']=frac(2,6,d)*speed
        row.update({f'p{d}':frac(0,6,d)for d in [4,6,8,10]})
        rows.append(row)
    with Path(f'tables/{tag}.csv').open('w',newline='')as f:
        w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
    for r in sorted(rows,key=lambda a:-a['train9']):
        print(r['b'],r['c'],round(r['speed']),round(r['thin'],1),*[f"{r[k]:.3g}"for k in ('train9','test9','test8','test6','p4')])
if __name__=="__main__":
    if sys.argv[1]=='labels':labels()
    elif sys.argv[1]=='run':run()
    else:summary()
