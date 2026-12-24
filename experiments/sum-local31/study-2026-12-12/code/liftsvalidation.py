from pathlib import Path
import csv, subprocess, hashlib, sys, tempfile
from fractions import Fraction as Q
if not __debug__:raise SystemExit('Run with assertions enabled')
for line in Path('SHA256SUMS').read_text().splitlines():
    digest,name=line.split('  ',1)
    assert hashlib.sha256(Path(name).read_bytes()).hexdigest()==digest,name
print('SHA256 OK',flush=True)
subprocess.run([sys.executable,'liftcheck.py'],check=True)
def load(p):
    data=list(csv.DictReader(open(p,newline='')))
    res={(r['counts'],r['k'],r['mu'],r['quantity']):r for r in data}
    assert len(data)==len(res)==24
    return res
def display(row):
    x,y=map(Q,(row['lo'],row['hi']))
    a,b=map(Q,(row['delta_lo'],row['delta_hi']))
    assert 0<x<=y<1 and 0<a<=b<Q(1,2)
    assert y-x<=Q(102,10**10) and b-a<=Q(2,10**12)
    assert round(x*10**6)==round(y*10**6)
    assert round(a*10**6)==round(b*10**6)
    assert 0<Q(row['witness_s'])<=1-Q(row['witness_t'])<=1
    return round(x*10**6),round(a*10**6)
actual=load('tables/liftproof.csv')
with tempfile.TemporaryDirectory()as d:
    p=Path(d)/'repeat.csv'
    subprocess.run([sys.executable,'liftcert.py',str(p)],check=True)
    rep=load(p)
assert actual.keys()==rep.keys()
for key,v in actual.items():
    u=rep[key]
    assert display(u)==display(v)
    for a,b in [('lo','hi'),('delta_lo','delta_hi')]:
        assert max(Q(v[a]),Q(u[a]))<=min(Q(v[b]),Q(u[b]))
# Check every displayed value in both tables, including the shared row.
v1=Path('tex/lifts.tex').read_text()
v2=Path('tex/lifts-evidence.tex').read_text()
def num(i):return f'0.{i:06d}'
for c in ['1','1 2','1 5','1 9']:
    t=[]
    for q in ['hit','proof']:
        group=[display(rep[c,'1/2',m,q])for m in ('0','1/40','1/2')]
        assert len(set(b for a,b in group))==1
        e='&'.join(num(a)for a,b in group)
        assert e in v2.replace(' ',''),(c,q,e)
        t.append(group)
    e='&'.join(map(num,[t[0][-1][1],t[0][-1][0],t[1][-1][0]]))
    assert e in v1.replace(' ',''),(c,e)
    assert all((a==b if c=='1' else a<b) for (a,_),(b,_)in zip(*t))
print('All 24 intervals, 4 distances and 2 typeset tables checked')
