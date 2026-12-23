"""One portable report generated from the audited tables. No view of an unfinished test."""
import csv,hashlib,collections,json,math,sys
from pathlib import Path
C=collections.Counter
root=Path('tables');dest=Path('../../outputs/baselines.html')
ext=['Sisyphus','rwAuto','rw5','rwA0','rw0','QDistEvol','QDistRndMW','BP-OSD']
def read(p):
    with open(p)as f:return list(csv.DictReader(f))
def exists(label,key='main'):return (root/(label+'-'+key+'.csv')).exists()
def table(label,key='main'):return read(root/(label+'-'+key+'.csv'))
def num(v):
    if v=='':return None
    try:return int(v)
    except ValueError:
        try:r=float(v);assert math.isfinite(r);return r
        except ValueError:return v
def sub(v,k):return {j:num(v[j])for j in k.split()}
def clean(d):return {k:num(v)for k,v in d.items()}
def panel(label):
    full=exists(label)
    if label=='sealed':
        if not full:return
        assert len(list(Path('results/sealed').glob('*.json.gz')))==192
    tag=label+(''if full else '-partial')
    if not exists(tag):return
    rows=table(tag,'runs')
    p=json.load(open('results/'+label+'/plan.json'))
    H=json.load(open(label+'.json'))
    n=len(p['seeds']);M=list(p['methods']);sec=int(p['seconds'])
    s=list(p['seeds']);ids={z['name']for z in rows};L=[]
    t=[b for b in [1,5,15,30,60,90,120,300,600,900,1200,1800] if b<=sec and 'w'+str(b)in rows[0]]
    assert t[-1]==sec and len(rows)==len(ids)*n*len(M)
    X={(z['name'],z['method'],int(z['seed'])):z for z in rows};assert len(X)==len(rows)
    for h in H:
        i=h['id']
        if i not in ids:continue
        L.append([i,h['family'],h['block'],h['n'],h['k'],[[num(X[i,m,r]['w'+str(u)])for u in t for r in s]for m in M]])
    assert len(L)==len(ids) and (len(L)==len(H))==full and len(set(C(z[1]for z in L).values()))==1
    main=[clean(x)for x in table(tag)]
    assert len(main)==len(M)-1+(label=='sealed')
    for a in main:
        U=M.index(a['method']);V=M.index(a['other'])
        pairs=[(sum(r[5][U][-n:]),sum(r[5][V][-n:]))for r in L if None not in r[5][U][-n:] and None not in r[5][V][-n:]]
        assert a['paired']==len(pairs) and a['wins']==sum(x<y for x,y in pairs) and a['losses']==sum(x>y for x,y in pairs)
        if pairs:assert abs(a['delta']-sum(x-y for x,y in pairs)/len(pairs)/n)<1e-8
    hosts=sorted(set(x['host'].split('.')[0]for x in rows))
    return dict(id=label,N=len(H),full=full,records=L,methods=M,seeds=s,budget=sec,times=t,checks=main,words=sum(int(x['improvements'])for x in rows),hosts=hosts,late=sum(int(x['late'])for x in rows),wall=max(float(x['wall'])for x in rows))
def proof():
    full=exists('proof')
    tag='proof'if full else 'proof-partial'
    if not exists(tag):return
    a=[clean(x)for x in table(tag)if x['group']=='all']
    r=[sub(x,'panel name family group n k method term proof proof_time weight lower upper reference')for x in table(tag,'runs')]
    b=[clean(x)for x in table(tag,'bounds')]
    assert all(not x['conflict']for x in b)
    for x in a:
        assert x['paired']==x['wins']+x['losses']+x['ties'] and x['words']==x['paired']
        if x['kind']=='proof' and x['attempted']:
            assert 0<x['rmst']<=x['budget']+.0001 and x['proof120']==x['proofs']
    return dict(full=full,rows=r,stats=a,bounds=b)
def history():
    v=[clean(x)for x in table('github','totals')if x['group']=='all']
    extra='ghext' if exists('ghext')else 'ghext-partial'
    e=[clean(x)for x in table(extra)if x['stratum']=='all']
    p=[clean(x)for x in table('public')]if exists('public')else []
    d=[clean(x)for x in table('public','pairs')]if p else []
    return dict(history=v,replay=e,public=p,pairs=d)
def build():
    panels=[v for v in map(panel,['common48','swift48','sealed'])if v]
    t=dict(panels=panels,external=ext,exact=proof(),**history())
    template=Path('../paper/rivals.html').read_text();assert template.count('%%PAYLOAD%%')==1
    js=json.dumps(t,ensure_ascii=False,separators=(',',':'),allow_nan=False);assert '</script'not in js
    body=template.replace('%%PAYLOAD%%',js)
    dest.write_text(body)
    print([(a['id'],len(a['records']),a['full'])for a in panels],len(t['exact']['bounds'])if t['exact']else 0,len(t['public']))
    print(dest,len(body),hashlib.sha256(dest.read_bytes()).hexdigest())
if __name__=="__main__":build()
