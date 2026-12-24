"""Recheck immutable paired records across logged scheduler restarts."""
from pathlib import Path
import gzip,sys,json,collections,hashlib,datetime
from divstats import META,verify,weight,canonical,digest,optimum
REGISTRY={
    'tablelong': [('189697',12,336,'node210-19','2026-12-13T13:53:37'),
                  ('189697',12,732,'node210-19','2026-12-13T18:37:18')],
    'divlong': [('189701',16,513,'node210-19','2026-12-13T16:54:42')],
}
def equiv_build(label):
    if label!='divlong':return {}
    doc=json.loads(Path('logs/divlong-builds.json').read_text())
    assert set(doc)=={'general','modelwide','search','wide','impulse','temper'}
    paths=['logs/divlong-189701-pre1/divlong-189701.out','logs/divlong-189701.out']
    logs=[Path(f).read_text()for f in paths]
    same={}
    for file,e in doc.items():
        assert e['identical_text'] and e['other']==0 and not e['examples']
        x,y=e['first'],e['second']
        assert x['size']==y['size'] and x['sections']['.text']==y['sections']['.text']
        for log,q in zip(logs,(x,y)):
            assert q['sha256']+'  build/divlong-189701/'+file in log
        same[file]=(x['sha256'],y['sha256'])
    return same
class Audit:
    def __init__(self,label):
        self.label=label
        self.equiv=equiv_build(label)
        self.snapshots=[]
        for i,(job,nt,count,host,stop)in enumerate(REGISTRY.get(label,[]),1):
            d=Path('logs',label+'-'+job+'-pre'+str(i))
            lines=(d/'before.sha256').read_text().splitlines()
            hashes={int(Path(t.split()[1]).name.split('.')[0]):t.split()[0]for t in lines}
            assert len(hashes)==len(lines)==count
            if (d/'sacct.txt').is_file():
                lines=[line.strip().split('|')for line in (d/'sacct.txt').read_text().splitlines()]
                assert any(z[0]==job and z[1]=='PREEMPTED'and z[3:5]==[stop,host]for z in lines)
                assert host in (d/'previous.out').read_text()
                assert any(z[0]==job and z[2]>stop and z[4]in(d/'next.out').read_text()for z in lines)
            else:
                log=(d/(label+'-'+job+'.out')).read_text()
                assert 'DUE TO PREEMPTION'in log and host in log and stop in log
            time=datetime.datetime.fromisoformat(stop).replace(tzinfo=datetime.timezone.utc).timestamp()
            self.snapshots.append((hashes,job,nt,host,time))
        self.placement={};self.times=collections.defaultdict(list);self.windows=collections.defaultdict(list);self.shas=collections.defaultdict(set)
        self.count=collections.Counter()
    def entry(self,i,raw,v):
        b=hashlib.sha256(raw).hexdigest();wave=0
        for hashes,job,nt,node,stop in self.snapshots:
            assert job==v['slurm'] and v['rank']==i%nt
            if i not in hashes:
                wave+=1
                assert v['rows'][0]['started']>=stop
                continue
            assert hashes[i]==b and v['host'].split('.')[0]==node
            assert v['rows'][-1]['started']+v['rows'][-1]['wall']<=stop+1
        g=(v['slurm'],wave);rank=v['rank'];cpu=v['cpu']
        assert len(cpu)==1
        slot=v['host'],cpu[0]
        assert self.placement.setdefault((g,rank),slot)==slot
        self.count[g]+=1
        if self.equiv:assert set(v['binaries'])==set(self.equiv)|{'rw'}
        for file,z in v['binaries'].items():
            if file in self.equiv:
                X=self.equiv[file];assert z==X[wave];z=X[0]
            self.shas[file].add(z)
        for record in v['rows']:
            x=record['started'];z=x+record['wall']
            self.times[slot].append((x,z));self.windows[g].extend((x,z))
        return f"{v['slurm']}.{wave}"
    def finish(self,complete):
        last=None
        for g in sorted(self.count):
            pp=[c for (a,k),c in self.placement.items()if a==g]
            assert len(pp)==len(set(pp))and len({c[0]for c in pp})==1
            if self.snapshots and complete:assert len(pp)==self.snapshots[0][2]
            if last!=None:assert last<=min(self.windows[g])
            last=max(self.windows[g])
            print('wave',g,pp[0][0],len(pp),'distinct slots',self.count[g],'groups')
        for c,h in self.times.items():
            runs=sorted(h)
            assert all(y0<=x1+.005 for (x0,y0),(x1,y1) in zip(runs,runs[1:])),c
        assert all(len(u)==1 for u in self.shas.values()),self.shas
def load(label,partial=False):
    dest=Path('results',label);p=json.loads((dest/'plan.json').read_bytes())
    allcases=json.load(open(label+'.json'));a={x['id']:x for x in allcases};META.update(a)
    assert len(a)==len(allcases)==len({x['rref_sha256']for x in allcases})
    cap=p['seconds'];batches=p['groups'];expected=len(batches)
    if partial:
        n=len({r['family']for r in allcases})*3;k=0
        while k<expected and (dest/f'{k:05}.json.gz').exists():k+=1
        k-=k%n;assert k>0;batches=batches[:k]
    else:assert len(list(dest.glob('*.json.gz')))==expected
    methods=sorted(batches[0][2]);seeds=sorted({g[1]for g in batches})
    assert len(seeds)==3
    rows=[];seen=set();count=0;H={}
    audit=Audit(label)
    for j,(name,seed,order) in enumerate(batches):
        if name not in H:
            x=H[name]=a[name];raw=Path('inputs',name+'.txt').read_bytes()
            assert digest(raw)==x['sha256'] and canonical(raw)==(x['n'],x['r'],x['rref_sha256'])
        raw=(dest/f'{j:05d}.json.gz').read_bytes();v=json.loads(gzip.decompress(raw))
        assert (v['name'],v['seed'])==(name,seed) and name in a
        assert order==[r['method'] for r in v['rows']] and sorted(order)==methods
        assert (name,seed)not in seen;seen.add((name,seed))
        task=audit.entry(j,raw,v)
        for r in v['rows']:
            verify(name,r['events']);count+=len(r['events'])
            assert r['wall']>0 and (r['wall']>=cap*.97 or optimum(name,r['events'][-1][1]))
            if 'bch_t'in H[name]['params']:assert all(w>=2*H[name]['params']['bch_t']+1 for t,w,s in r['events'])
            if H[name]['family']in('self-dual','even'):assert all(w%2==0 for t,w,s in r['events'])
            r.update(name=name,seed=seed,job=task,cpu=v['cpu'][0]);rows.append(r)
    audit.finish(not partial)
    assert partial or H==a
    assert len(seen)==len(H)*len(seeds)
    assert len(set(collections.Counter(v['family']for v in H.values()).values()))==1
    print('interim'if partial else 'verified',label,len(H),len(rows),count,'valid words, missing',sum(weight(r,cap)>a[r['name']]['n']for r in rows),flush=True)
    return p,H,methods,seeds,rows
if __name__=='__main__':load(sys.argv[1],'--partial'in sys.argv)
