from compareresults import *
from prepare import canonical
label=sys.argv[1]
assert label in ('swift48','common48')
d=P('results',label);A={r['id']:r for r in json.load(open(label+'.json'))}
p=json.load(open(d/'plan.json'));sha=digest((d/'plan.json').read_bytes());s=p['seeds']
o={};R=[];a={};tmp={}
for j,(i,k,order) in enumerate(p['groups']):
    path=d/f'{j:05d}.json.gz'
    if path.exists():o[i,k]=(path,j,order)
for i,h in A.items():
    if not all((i,k)in o for k in s):continue
    a[i]=h;b=P('inputs',i+'.txt').read_bytes()
    assert digest(b)==h['sha256']and canonical(b)==(h['n'],h['r'],h['rref_sha256'])
    rows=[int(r,2)for r in b.splitlines()]
    for k in s:
        f,j,order=o[i,k];x=json.load(gzip.open(f));assert (i,k,order)==(x['name'],x['seed'],[y['method']for y in x['rows']])
        assert x['plan_sha']==sha and j%x['tasks']==x['rank'] and len(x['cpu'])==1
        assert tmp.setdefault((x['allocation'],x['cpu'][0]),x['rank'])==x['rank']
        for y in x['rows']:
            verify(h,rows,y['events'],y['wall']);y.update(name=i,n=h['n'],seed=k);R.append(y)
print('provisional, affected by finish order',len(o),len(a),len(set(h['family']for h in a.values())))
if a:
    tab=[r for r in contrast(p,a,R,p['seconds'])if r['group']=='all']
    dump('tables/'+label+'-interim.csv',tab)
    for r in tab:
        print(r['other'],*[round(r[k],4)if r[k]!=None else None for k in 'paired our_mean other_mean delta wins losses ties missing_other'.split()])
