"""Frozen contrasts for heterogeneous parity-check presentations."""
import collections,csv,json,math,sys,statistics
from pathlib import Path
from statistics import mean,median
from stats import data,weight,META
from analysis import paired,randomization,write
from prepare import digest,canonical
from portfolio import XL,I4,I10,D2,BASE
PAIR='ma-75-0-0-128-1-12-2048-0'
def assess(label):
    cases={x['id']:x for x in json.load(open(label+'.json'))}
    for v in cases.values():META[v['id']]=v
    plan,rows=data(label)
    print(label,len(rows),'trajectories',len(cases),'matrices')
    known={x['name']:int(x['d'])for x in csv.DictReader(open('tables/ieee-audit.csv')) if x['agree']=='True'}
    assert len(known)==38
    slots={};A=collections.defaultdict(dict);binaries=collections.defaultdict(set)
    cap=plan['seconds'];methods=sorted(plan['groups'][0][2]);seeds=sorted(set(x[1] for x in plan['groups']))
    assert len(seeds)==3
    assert len(rows)==len(methods)*len(cases)*3
    for name,i,order in plan['groups']:assert sorted(order)==methods
    timing=[]
    for r in rows:
        h=r['name'];i=r['seed'];m=r['method']
        assert len(r['cpu'])==1 and r['wall']>=.97*cap
        k=(r['slurm'],r['rank']);slot=(r['host'],r['cpu'][0])
        assert slots.setdefault(k,slot)==slot
        for program,binary in r['counts'].get('programs',{}).items():binaries[program].add(binary)
        if m.startswith('rw'):binaries['rw'].add(r['binaries']['rw'])
        assert m not in A[h,i]
        A[h,i][m]=r
        if h in known:
            assert known[h]==cases[h]['target']
            assert all(w>=known[h]for _,w,_ in r['events'])
        timing.append(dict(name=h,seed=i,method=m,wall=r['wall'],cap=cap,first=r['events'][0][0],weight=weight(r,cap),
                         steps=r['counts'].get('bases'),cpu=slot[1],job=k[0],overrun=max(0,r['wall']-cap)))
    assert all(len(s)==1 for s in binaries.values())
    assert len(set(slots.values()))==len(slots)
    assert set(A)==set((h,i)for h in cases for i in seeds)
    for (h,i),a in A.items():
        assert sorted(a)==methods
        assert len({(r['host'],tuple(r['cpu']),r['slurm'])for r in a.values()})==1
    for h,v in cases.items():
        raw=Path('inputs',h+'.txt').read_bytes()
        assert digest(raw)==v['sha256']and canonical(raw)==(v['n'],v['n']-v['k'],v['rref_sha256'])
    write(label+'-runs',timing)
    groups=collections.defaultdict(list)
    for h,x in cases.items():
        groups['all'].append(h);groups[x['family']].append(h)
        groups[f"J{x['J']}L{x['L']}"].append(h)
        if label=='public69':groups['ieee'if h in known else'other'].append(h)
    def cell(h):
        x=cases[h]
        return (x['family'],x['J'],x['L'],x['z'])if label=='mixnew'else 0
    def delay(h,i,m):
        trial=A[h,i][m]
        return min([time for time,w,_ in trial['events']if w==known[h]and time<=cap]+[cap])
    out=[];dif=[];matrix=[]
    for t in (cap,.1,1.):
        num={(h,i,m):weight(r,t) for (h,i),d in A.items()for m,r in d.items()}
        for name,v in sorted(cases.items()):
            matrix.append(dict(name=name,family=v['family'],n=v['n'],k=v['k'],J=v['J'],L=v['L'],time=t,d=known.get(name),
                          **{m:mean(num[name,i,m]for i in seeds)for m in methods}))
        for group,hs in groups.items():
            if t!=cap and group not in ('all','ieee','other'):continue
            for m in methods:
                values=[num[h,i,m]for h in hs for i in seeds]
                pp=[100*num[h,i,m]/cases[h]['n']for h in hs for i in seeds]
                best=[min(num[h,i,m]for i in seeds)for h in hs]
                gap=[num[h,i,m]-min(num[h,i,j]for j in methods)for h in hs for i in seeds]
                misses=sum(num[h,i,m]>cases[h]['n']for h in hs for i in seeds)
                row=dict(group=group,method=m,time=t,matrices=len(hs),starts=len(values),mean=mean(values),percentage=mean(pp),
                         best3=mean(best),best_gap=mean(gap),ties=sum(not g for g in gap),miss=misses)
                if all(h in known for h in hs):
                    target=[known[h]for h in hs for i in seeds]
                    row.update(exact=sum(a==b for a,b in zip(values,target)),excess=mean(a-b for a,b in zip(values,target)),
                               matrices_hit=sum(w==known[h]for h,w in zip(hs,best)),delay=mean(min(t,delay(h,i,m))for h in hs for i in seeds))
                out.append(row)
                for primary in ([XL]if group!='all'else [XL,'degree','race']):
                    if m==primary:continue
                    blocks={h:[num[h,i,primary]-num[h,i,m]for i in seeds]for h in hs}
                    row=dict(group=group,time=t,primary=primary,other=m)
                    row.update(paired(blocks,cell,20000 if group=='all' and t==cap else 2000))
                    if group=='all'and t==cap and primary==XL and m==PAIR:
                        row.update(p_exact=randomization(blocks))
                        print('primary',row)
                    dif.append(row)
    write(label+'-totals',out);write(label+'-contrast',dif);write(label+'-matrix',matrix)
    for group in ('all','ieee','other'):
        for x in sorted([a for a in out if a['group']==group and a['time']==cap],key=lambda x:x['mean']):
            print(group,x['method'],round(x['mean'],3),x['miss'],x.get('exact',''),x.get('matrices_hit',''),round(x.get('delay',0),4))
if __name__=='__main__':
    for label in sys.argv[1:]:assess(label)
