from creditcheck import *
from gapverify import save
import gzip,statistics as st,collections
def analyze(label="kumar"):
    dest=Path("results",label);p=json.load(open(dest/'plan.json'));summary=[];levels=[];index={}
    hosts={};tar={};modes={};hashes=set()
    a0={a["id"]:a for a in p['items']}
    assert len(list(dest.glob('*.json.gz')))==len(p['groups'])
    if label=="kumar":
        for n in NAMES:
            g,d=generator(n)
            index[n]={int(x.split()[1])for x in Path("logs",f"gsi{n}-gap.log").read_text().splitlines()if x.startswith('M ')}
    for q,grp in enumerate(p['groups']):
        name,j,seed,stride,rev,specs=grp
        u=json.load(gzip.open(dest/f'{q:05d}.json.gz'));assert u['group']==grp
        loc=u['host'],tuple(u['cpu']);assert len(loc[1])==1
        assert hosts.setdefault((u['slurm'],u['rank']),loc)==loc
        hashes.add(tuple(sorted(u['binaries'].items())))
        a=a0[name];n=a['n'];k=a['k'];raw=Path("inputs",name+'.txt').read_bytes()
        assert digest(raw)==a['sha']
        n0,h,_,v=gen(raw);assert n0==n
        if label=="kumar":g,d=generator(n)
        else:g=systematic(v,k);d=a.get('d_reference')
        assert len(g)==k and all(not (x&y).bit_count()%2 for x in g for y in h)
        assert [x['tag']for x in u['rows']]==[z[0]for z in specs]
        for (m,rule,bonus,last,cnt),x in zip(specs,u['rows']):
            assert x['settings']==[rule,bonus,last,cnt,stride,rev]
            r,reps,steps=verify(n,g,h,x['log'],x['settings'],(d,None) if d else None)
            if r['solved']:
                assert tar.setdefault(name,r['upper'])==r['upper']
                if cnt:
                    if label=="kumar":assert set(reps)==index[n] and r['num']==PREV.get(n,r['num'])
                    assert modes.setdefault(name,set(reps))==set(reps)
            assert x['wall']+1e-5>=r['seconds']
            done=r['solved'] and x['wall']<=p['cap']
            summary.append(dict(name=name,n=n,k=k,family=a.get('family','Kumar'),run=j,method=m,job=u['slurm'],core=u['cpu'][0],stride=stride,reverse=rev,
                        counted=cnt,finished=int(done),wall=x['wall'],time=x['wall']if done else p['cap'],**r))
            for t,b,c,d0 in steps:levels.append(dict(name=name,n=n,k=k,run=j,method=m,t=t,block=b,checks=c,best=d0))
    assert len(set(hosts.values()))==len(hosts)
    print(label,'groups',len(p['groups']),'runs',len(summary),'completed',sum(v['finished']for v in summary),'exact',len(tar),'hashes',len(hashes),'jobs',set(x[0]for x in hosts))
    save(label+'-runs',summary);save(label+'-layers',levels)
    if label=="kumar":
        results=[]
        for n in NAMES:
            for tag in ['plain','anchored','anchorTie','stair','stairTie','pairs','scalar','scalarAnchor','proof']:
                sel=[v for v in summary if v['n']==n and v['method']==tag]
                if not sel:continue
                assert len(sel)==3
                r=dict(n=n,method=tag,completed=sum(v['finished']for v in sel),mean=st.mean(v['time']for v in sel),median=st.median(v['time']for v in sel),
                       work=st.median(v['work']for v in sel),width=sel[0]['k'])
                print(n,tag,r['completed'],round(r['median'],4),r['work'])
                results.append(r)
        save(label+'-times',results)
    return summary
def systematic(v,k):
    basis={}
    for i,c in enumerate(v[:k]):
        y=1<<i
        while c:
            j=c.bit_length()-1
            if j not in basis:basis[j]=(c,y);break
            a,b=basis[j];c^=a;y^=b
    assert len(basis)==k
    g=[0]*k
    for i,c in enumerate(v):
        y=0
        while c:
            a,b=basis[c.bit_length()-1];c^=a;y^=b
        while y:
            q=y&-y;g[q.bit_length()-1]|=1<<i;y^=q
    return g
if __name__=="__main__":
    import sys
    analyze(*sys.argv[1:])
