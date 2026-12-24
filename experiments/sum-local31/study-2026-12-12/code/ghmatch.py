"""Replay all historical common observations in the 67-code catalogue against the GitHub H."""
import csv, gzip,json,hashlib,collections
from pathlib import Path
import ghaudit
def cross():
    rows,H=ghaudit.check()
    A={}
    for x in csv.DictReader(open("tables/catalog-runs.csv")):
        i=x['name'];s=int(x['seed']);r=rows[i]
        assert int(x['target'])==r['reference']and int(x['n'])==r['n']and int(x['k'])==r['k']
        if Path('inputs',i+'.txt').is_file():assert ghaudit.sha(Path('inputs',i+'.txt').read_bytes())==r['H_sha256']
        assert (i,s) not in A
        A[i,s]=x
    P=json.load(open("results/catalog/plan.json"));budget=P["seconds"]
    groups={(i,s):m for i,s,m in P["groups"]}
    assert groups.keys()==A.keys() and len(A)==201 and len({i for i,s in A})==67
    M=sorted(next(iter(groups.values())))
    need={(i,s,m) for (i,s),ls in groups.items()for m in ls}
    assert len(need)==len(A)*len(M)==2814
    counts=0;events={}
    with gzip.open("results/catalog/events.jsonl.gz","rt")as f:
        for line in f:
            a=json.loads(line);i=a['name'];s=a['seed'];m=a['method'];r=rows[i]
            key=i,s,m;need.remove(key)
            prev=0.;best=r['n']+1
            for t,w,sup in a['events']:
                assert prev<=t<=a['wall']+1e-4 and w<best
                ghaudit.witness(r,H[i],sup,w)
                prev=t;best=w;counts+=1
            e=[x for x in a['events']if x[0]<=budget]
            assert e and e[-1][1]==int(A[i,s][m]),(key,e)
            events[key]=e
    assert not need
    ids=sorted({i for i,s in A})
    print('catalogue',len(ids),'same H,',len(A),'starts',len(events),'runs,',counts,'words verified')
    out=[]
    for group in ['all','Webster','outside','six','LDPC','Hernando','Legacy','CodeTables']:
        def select(i):
            r=rows[i]
            web=r['group']in ('CodeTables','LDPC')
            bad=r['exact'] and r['reference']!=r['local']['m4riRW']['weight']
            return {'Webster':web,'all':True,'outside':not web,'six':bad}.get(group,r['group']==group)
        for t in (0.01,.05,.1,.25,.5,1,2,4):
            for m in M:
                hits=collections.defaultdict(list);missing=0
                for i,s in A:
                    if not select(i):continue
                    e=events[i,s,m];ref=rows[i]['reference']
                    event=next((x for x in e if x[1]<=ref and x[0]<=t),None)
                    missing+=int(e[0][0]>t)
                    hits[i].append((event is not None,event[0] if event else t))
                obs=[v for z in hits.values() for v in z]
                out.append(dict(group=group,method=m,seconds=t,H=len(hits),starts=len(obs),hits=sum(x for x,y in obs),
                    all3=sum(all(x for x,y in h) for h in hits.values()),any3=sum(any(x for x,y in h) for h in hits.values()),
                    missing=missing,mean_capped_seconds=sum(y for x,y in obs)/len(obs)))
    ghaudit.write("matches",out)
    print('All, 67 H',[(x['method'],x['hits'],x['all3'])for x in out if x['group']=='all'and x['seconds']==4])
    print('Hard six',[(x['method'],x['hits'])for x in out if x['group']=='six'and x['seconds']==4])
    table=[]
    for i,r in rows.items():
        lab=r['group']if r['group']!='Legacy'else ('Legacy'if r['exact']else 'open')
        ref=r['reference']or min(x['weight']for x in r['local'].values()if x.get('weight'))
        table.append(dict(id=i,group=lab,n=r['n'],k=r['k'],type='exact'if r['exact']else('bound'if r['reference']else'best'),target=ref,
                          matched=int(i in ids),H_sha256=r['H_sha256'],**{m:sum(int(a[m])<=ref for (j,s),a in A.items()if j==i) if i in ids else ''for m in M}))
    ghaudit.write("H",table)
    return rows,H,events
if __name__=="__main__":cross()
