import math,csv,random,itertools,statistics as st
from collections import defaultdict
from pathlib import Path
R=Path('results')
def read(f):return list(csv.DictReader((R/f).open()))
def output(f,rows):
    with (R/f).open('w') as g:
        w=csv.DictWriter(g,fieldnames=rows[0].keys()); w.writeheader();w.writerows(rows)
raw=read('raw.csv')
schedule=read('schedule.csv')
assert len(raw)==len(schedule)==480
pairs=defaultdict(dict)
for a,b in zip(raw,schedule):
    assert all(a[k]==v for k,v in b.items())
    pairs[a['matrix'],a['seed'],a['rep']][a['method']]=a
metrics=['core','total','sweep','cpu','init','active','allocated','state']
group=defaultdict(list)
ratio=[]
for (name,seed,rep),p in pairs.items():
    a,b=p['sum'],p['linear']
    assert all(a[k]==b[k] for k in 'n k width bases swaps inserts queries checks initial best postbest extracount'.split())
    for r in (a,b):
        r['state']=sum(int(r[key]) for key in ('common','hstorage','allocated'))
    vals={key:math.log(float(a[key])/float(b[key])) for key in metrics}
    for key in ['core','total','sweep','init']:
        for m,r in p.items():vals[m+'_'+key]=float(r[key])*1000
    cell=(int(a['n']),int(a['k']))
    group[cell,name].append(vals)
    ratio.append(dict(matrix=name,seed=seed,rep=rep,best=a['best'],initial=a['initial'],rounds=a['rounds'],**{k:math.exp(vals[k]) for k in metrics}))
output('pairs.csv',ratio)
cells=defaultdict(list)
for (cell,name),g in sorted(group.items()):
    assert len(g)==4
    cells[cell].append({key:st.fmean(row[key] for row in g) for key in g[0]})
assert len(cells)==20 and all(len(g)==3 for g in cells.values())
rng=random.Random(41216)
B=20000
# Each triple is a complete sample with replacement within a cell.
draws={c:rng.choices(range(27),k=B) for c in cells}
def summarize(label,cs):
    g=[x for c in cs for x in cells[c]]
    result=dict(group=label,matrices=len(g),wins=sum(x['core']>0 for x in g))
    for key in g[0]:
        avg=st.fmean(x[key] for x in g)
        result[key]=math.exp(avg) if key in metrics else avg
        if key not in ['core','total','sweep']:continue
        acc=[0.0]*B
        for c in cs:
            ls=[x[key] for x in cells[c]]
            means=[sum(t)/len(g) for t in itertools.product(ls,repeat=3)]
            acc=[v+means[j] for v,j in zip(acc,draws[c])]
        acc.sort()
        result[key+'_lo']=math.exp(acc[B//40]);result[key+'_hi']=math.exp(acc[B-1-B//40])
    return result
rows=[]
for n in [600,1200,2400,4080,'all']:
    ss=summarize(n,[c for c in cells if n=='all' or c[0]==n])
    rows.append(ss)
    print(n,' '.join('%s=%.4f'%(k,ss[k]) for k in ['wins','core','core_lo','core_hi','total','total_lo','total_hi','sweep','cpu','active','state']))
output('summary.csv',rows)
rows=[]
for n,k in cells:
    s=summarize(f'{n}/{k}',[(n,k)])
    m={d['method']:d for d in raw if int(d['n'])==n and int(d['k'])==k}
    s.update(n=n,k=k,rounds=m['sum']['rounds'],width=m['sum']['width'])
    for key in ['slots','active','allocated']:
        for method,r in m.items():s[method+'_'+key]=r[key]
    rows.append(s)
    print(s['group'],s['rounds'],round(s['core'],3),round(s['total'],3),round(s['sweep'],3),round(s['active'],2))
output('cells.csv',rows)
for order in ('sum','linear'):
    print(order,'first:',math.exp(st.fmean(math.log(row['core']) for row,p in zip(ratio,pairs.values()) if p[order]['pos']=='0')))
print('unique rounds',sum(int(a['rounds']) for a in raw[::4]))
print('unique extra',sum(int(a['extra']) for a in raw[::4]))
print('Largest core/cpu:',max(float(r['core'])/float(r['cpu']) for r in raw))
