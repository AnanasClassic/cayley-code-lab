"""Reconstruct the first hit by cumulative predicted number of hits. No search.
python3 -B diagnostic.py [path/to/area600-research.zip]"""
from pathlib import Path
import math,tarfile,sys,zipfile,io,gzip,json,csv,statistics as st,random
from functools import lru_cache
from collections import Counter,defaultdict
assert __debug__
levels=(.1,.5,1.,2.,3.,5.)
here=Path(__file__).parent.resolve()
archive=Path(sys.argv[1]) if len(sys.argv)>1 else here/'area600-research.zip'
if len(sys.argv)==1 and not archive.exists():
    archive=here.parent.parent/'outputs/area600-research.zip'
@lru_cache(None)
def bin_cdf(n):
    a=1;v=[1];den=1<<n
    for j in range(1,n+1):
        a=a*(n+1-j)//j;v.append(v[-1]+a)
    return [t/den for t in v]
@lru_cache(None)
def prob(r,j,p,b,tau):
    v=bin_cdf(r-48-b)
    return math.fsum(math.comb(48,i)*v[min(len(v)-1,j-2*p-i)] for i in range(tau+1) if j>=2*p+i)/(1<<48)
def calc(v,ref):
    n,k,j=int(ref['n']),int(ref['k']),int(ref['target'])
    tr=[line.split() for line in v['info']['trace']]
    group=lambda a:[s for s in tr if s[0]==a]
    pilot,=group('P'); build,=group('B')
    pp=int(pilot[2]);offset=pp
    assert j<int(build[4]) and v['seconds']==600 and v['method']=='area'
    hit=next((x for x in group('U') if int(x[2])<=j),None)
    stop=int(hit[4]) if hit else v['info']['stats'][0]
    if hit:
        assert hit[6]=='area' and stop>pp
        assert [(a,b) for a,b,_ in v['events'] if b<=j][0]==(float(hit[1]),int(hit[2]))
    total=0.;peak=0.;pred_time=0.;wall=0.;done=0;slots=set();records=group('C');params=set()
    for a in group('A'):
        _,start,end,w,action,p,g,b,tau,cost,decision,count,finish=a
        start,finish,decision,cost=map(float,(start,finish,decision,cost))
        p,g,b,tau,count,action=map(int,(p,g,b,tau,count,action))
        if not count:continue
        params.add(p);slots.add((1<<b)*g)
        assert action>=0 and tau==action%49
        _,pc,gc,bc,m,base=records[action//49]
        assert [p,g,b]==list(map(int,(pc,gc,bc)))
        m=float(m);lam=m*prob(n-k,j,p,b,tau)
        expected=float(base)+float(pilot[3+p])*m*bin_cdf(48)[tau]
        assert math.isclose(cost,expected,rel_tol=1e-10)
        wall+=finish-start-decision;pred_time+=cost*count
        if offset<stop:
            assert int(w)>j
            take=min(stop-offset,count)
            if hit and offset+take==stop:
                assert float(hit[1])>=start and float(hit[1])<=finish and take==count
            peak=max(peak,lam);total+=take*lam;done+=take
        offset+=count
    assert offset==v['info']['stats'][0] and done==stop-pp and done>0
    assert params=={2} and len(slots)==1
    return dict(id=v['id'],seed=v['seed'],n=n,k=k,j=j,slots=slots.pop(),passes=offset-pp,
                to_stop=done,hit=int(hit is not None),first_s=float(hit[1]) if hit else '',
                exposure=total,step_max=peak,wall_over_prediction=wall/pred_time)
def summary(rows):
    results={}
    for s in levels:
        hits=sum(x['hit'] and x['exposure']<=s for x in rows)
        cens=sum(not x['hit'] and x['exposure']<=s for x in rows)
        results[str(s)]=dict(hits=hits,censored=cens,forecast=1.-math.exp(-s))
    costs=[x['wall_over_prediction']for x in rows]
    return dict(N=len(rows),by_exposure=results,at_midpoint=sum(x['hit'] and x['first_s']<=math.sqrt(600) for x in rows),
               total_hits=sum(x['hit']for x in rows),max_increment=max(x['step_max']for x in rows),
               median_cost_ratio=st.median(costs),max_cost_ratio=max(costs),min_cost_ratio=min(costs),
               median_passes=st.median(x['passes']for x in rows))
def main():
    rows=[]
    with zipfile.ZipFile(archive)as z:
        lookup={(r['id'],int(r['seed'])):r for r in csv.DictReader(io.StringIO(z.read('review/capacity.csv').decode()))}
        for host in ('bench','common'):
            with tarfile.open(fileobj=io.BytesIO(z.read('snapshots/'+host+'.tar'))) as tar:
                for f in tar.getmembers():
                    if f.name.endswith('_area.json.gz'):
                        v=json.loads(gzip.decompress(tar.extractfile(f).read()))
                        rows.append(calc(v,lookup.pop((v['id'],v['seed']))))
    assert not lookup and len(rows)==120
    rows.sort(key=lambda x:(x['n'],x['k'],x['id'],x['seed']))
    with (here/'hits.csv').open('w',newline='')as f:
        csvout=csv.DictWriter(f,fieldnames=rows[0]);csvout.writeheader();csvout.writerows(rows)
    by_h=defaultdict(list)
    for r in rows:by_h[r['n'],r['k'],r['id']].append(int(r['hit'] and r['exposure']<=1))
    cells=defaultdict(list)
    for (n,k,h),v in sorted(by_h.items()):
        assert len(v)==2
        cells[n,k].append(sum(v))
    assert len(cells)==20 and all(len(v)==3 for v in cells.values())
    rng=random.Random(16122026)
    boot=sorted(sum(sum(rng.choices(s,k=3)) for s in cells.values())for _ in range(20000))
    out={'all':summary(rows)}
    out['all']['interval_counts_at_one']=[boot[500],boot[19499]]
    for attr in ('n','seed'):
        for val in sorted(set(r[attr]for r in rows)):
            out[str(val)]=summary([r for r in rows if r[attr]==val])
    (here/'hits.json').write_text(json.dumps(out,indent=2)+'\n')
    print('Group, trials, hits at 0.1/0.5/1/2/3/5, censored, max step, median time ratio, hits at sqrt(600), at end')
    for name,r in out.items():
        print(name,r['N'],[l['hits'] for l in r['by_exposure'].values()],
              [l['censored']for l in r['by_exposure'].values()],round(r['max_increment'],5),round(r['median_cost_ratio'],3),r['at_midpoint'],r['total_hits'])
if __name__=='__main__':main()
