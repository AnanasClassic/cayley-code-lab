"""Independent verification of the dated Cayley Code Lab benchmark. Python 3.10+."""
import csv, io, hashlib, zipfile, json, statistics, gzip, collections
from pathlib import Path
C=collections.Counter
root=Path("ghcheck");out=Path("tables");out.mkdir(exist_ok=True)
tag="7bcecd7c1addb49c9a28c043696b2ef2645ccbd0"
def sha(b):return hashlib.sha256(b).hexdigest()
def write(f,items):
    with open(out/('github-'+f+'.csv'),'w',newline='')as f:
        t=csv.DictWriter(f,fieldnames=list(items[0]));t.writeheader();t.writerows(items)
def mat(b,n,k):
    u=b.splitlines();assert len(u)==k and all(len(s)==n and set(s)<=set(b"01") for s in u)
    d={}
    for s in u:
        v=int(s[::-1],2)
        while v and v.bit_length() in d:v^=d[v.bit_length()]
        assert v;d[v.bit_length()]=v
    return list(d.values())
def witness(r,h,x,w):
    assert isinstance(w,int) and w>0 and (not r['exact'] or w>=r['reference'])
    assert len(set(x))==len(x)==w and all(isinstance(v,int)and 1<=v<=r['n']for v in x)
    z=sum(1<<(i-1)for i in x)
    assert z.bit_count()==w and all(not ((z&v).bit_count()&1)for v in h)
def check():
    raw=(root/'benchmarks.zip').read_bytes()
    assert sha(raw)=='ff0347fd38bc5d2f9ca6cc82724ca9e360ba9950bea437c4bbef49dd885f7e8b'
    assert hashlib.sha1(b'blob '+str(len(raw)).encode()+b'\0'+raw).hexdigest()=='4f7ff0d4b840808c078dcafe35589e69f7ebca08'
    z=zipfile.ZipFile(io.BytesIO(raw));assert z.testzip() is None
    for f in ('benchmarks.json','runs.csv','results.jsonl'):
        if (root/f).is_file():assert z.read(f)==(root/f).read_bytes()
    a=json.loads(z.read('benchmarks.json'))
    rows={r['id']:r for r in a};assert len(a)==len(rows)==171
    A=list(csv.DictReader(io.StringIO(z.read('runs.csv').decode('utf-8-sig'))))
    q={(r['id'],r['method']):r for r in A}
    assert len(q)==len(A) and set(q)=={(r['id'],m)for r in a for m in set(r['local'])|set(r['paper'])}
    H={};sup=C();scal=C()
    for r in a:
        i=r['id'];n=r['n'];k=r['k'];b=z.read(f'H/{i}.txt')
        assert sha(b)==r['H_sha256']
        h=H[i]=mat(b,n,n-k)
        if r['group']!='Legacy':
            g=mat(z.read(f'G/{i}.txt'),n,k)
            assert all(not ((u&v).bit_count()&1) for u in g for v in h)
        for m in set(r['local'])|set(r['paper']):
            y=q[i,m];p=r['paper'].get(m,{})
            x=r['local'].get(m,{})
            for key,src in (('local_weight',x.get('weight')),('status',x.get('status')),('paper_weight',p.get('weight')),('paper_completed',p.get('completed')),('reference',r['reference']),('exact',r['exact']),('limit',x.get('limit')),('n',n),('k',k),('trials',10000 if m=='m4riRW'else x.get('trials')),('at_returned_weight',x.get('at_returned_weight'))):
                assert y[key]==('' if src is None else str(src)),(i,m,key,y[key],src)
            for key,src in (('local_seconds',x),('paper_seconds',p)):
                assert (float(y[key]) if y[key] else None)==src.get('seconds'),(i,m,key)
            if not x:continue
            w=x.get('weight')
            assert x['seconds']>=0 and x['status'] in ('completed','word','timeout','no_word')
            if x['status'] in ('completed','word'):assert w
            if x['status']=='completed' and r['exact']:assert w==r['reference']
            if w:
                if r['exact']:assert r['reference']<=w<=n
                if x.get('support'):
                    witness(r,h,x['support'],w);sup[m]+=1
                else:
                    assert m in ('GUAVA','GUAVA-MW','BZ5','BZ-vector')or m.startswith('Table1')
                    scal[m]+=1
            else:assert not x.get('support')
    rawrw=[json.loads(s)for s in z.read('results.jsonl').splitlines()];assert len(rawrw)==len(set(t['id']for t in rawrw))==171
    for t in rawrw:
        r=rows[t['id']];x=r['local']['m4riRW']
        assert all(v in t['args']for v in ['seed=347','steps=10000','pairs=0','rw_opt=0','threads=1'])
        assert t['support_1_based']==x['support'] and t['weight']==x['weight'] and t['H_sha256']==r['H_sha256']
    print('Snapshot',tag,len(a),'full ranks,',len(A),'CSV rows,',sum(len(r['local']) for r in a),'local,',sum(sup.values()),'with witnesses,',sum(scal.values()),'weights only')
    print('Supports',dict(sup),'weights',dict(scal))
    hard={r['id'] for r in a if r['exact'] and r['local']['m4riRW']['weight']!=r['reference']}
    for f,base in [('pairs',1001),('timed',2001)]:
        trials=[json.loads(s) for s in z.read(f+'.jsonl').splitlines()]
        d={(t['id'],t['seed'],t['pairs']):t for t in trials}
        assert len(trials)==len(d)==120 and set(d)=={(i,s,p) for i in hard for s in range(base,base+10) for p in (0,5)}
        for t in trials:witness(rows[t['id']],H[t['id']],t['support'],t['weight'])
        wins=C((d[i,s,5]['weight']>d[i,s,0]['weight'])-(d[i,s,5]['weight']<d[i,s,0]['weight']) for i in hard for s in range(base,base+10))
        print(f,len(d),'hits',[sum(t['weight']==rows[t['id']]['reference'] for t in trials if t['pairs']==p) for p in (0,5)],'signs',dict(wins))
    print('difficult',sorted(hard))
    summaries=[];missed=[]
    for group,select in [('all',lambda r:True),('Webster',lambda r:r['group'] in ('CodeTables','LDPC')),('CodeTables',lambda r:r['group']=='CodeTables'),('Table4',lambda r:r['group']=='CodeTables'and r['n']<=100),('LDPC',lambda r:r['group']=='LDPC'),('CALGO',lambda r:r['group']=='Hernando'),('Legacy',lambda r:r['group']=='Legacy'),('hard6',lambda r:r['id']in hard)]:
        g=[r for r in a if select(r)]
        for source in ['local','paper']:
            for m in sorted(set(m for r in g for m in r[source])):
                p=[r for r in g if m in r[source]];rr=[r[source][m] for r in p]
                C0=C('exact' if r['exact']else 'bound' if r['reference']else 'open' for r in p)
                def hit(r):
                    t=r['reference'] or min(x['weight'] for x in r['local'].values()if x.get('weight'))
                    ok=r[source][m].get('weight',r['n']+1)<=t if r[source][m].get('weight') else False
                    if group=='all' and source=='local'and not ok:
                        missed.append(dict(id=r['id'],method=m,status=r[source][m]['status'],weight=r[source][m].get('weight'),target=t,exact=r['exact'],open=r['reference']is None))
                    return ok
                C1=C('exact' if r['exact']else 'bound' if r['reference']else 'open' for r in p if hit(r))
                summaries.append(dict(group=group,source=source,method=m,available=len(rr),target_hits=sum(C1.values()),**{k:C0[k]for k in ('exact','bound','open')},**{k+'_hits':C1[k]for k in ('exact','bound','open')},supports=sum(bool(x.get('support'))for x in rr),weights=sum(bool(x.get('weight'))for x in rr),completed=sum(x.get('status')=='completed' or x.get("completed")==True for x in rr),timeouts=sum(x.get('status')=='timeout' for x in rr),no_word=sum(x.get('status')=='no_word'for x in rr),median_sec=statistics.median(x['seconds']for x in rr)))
    write('totals',summaries);write('misses',missed)
    for r in summaries:
        if r['group']=='all'and r['source']=='local' and r['available']>1:print(r['method'],r['exact_hits'],r['bound_hits'],r['open_hits'],r['supports'],r['timeouts'],r['no_word'])
    return rows,H
if __name__=='__main__':check()
