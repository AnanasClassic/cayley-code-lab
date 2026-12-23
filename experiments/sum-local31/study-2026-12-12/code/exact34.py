from ratesdiag import *
files={x["name"]:f for f in glob.glob("../tmp/curves/results/scale360/*.json.gz")for x in [json.load(gzip.open(f))] if x["seed"]==36122101}
from itertools import combinations
from pathlib import Path
import csv
out=next(Path('../../outputs').glob('01a*'))/'regular34.csv'
with out.open('w')as fp:
 w=csv.writer(fp);w.writerow(['id','n','k','distance','weight4_count','local_route_ms','local_ms','rwAuto_ms','Sisyphus_ms'])
 for g,n,t,r,b,h,e,i in sorted(A,key=lambda a:a[1]):
  if g!='regular':continue
  raw=Path('scaleH',i+'.txt').read_bytes()
  a=[int(bytes(s),2)for s in zip(*raw.splitlines())]
  assert len(set(a))==len(a)==n and all(x.bit_count()==3 for x in a)
  pairs=c.Counter(x^y for x,y in combinations(a,2))
  ct=sum(v*(v-1)//2 for v in pairs.values())//3
  assert (4 if ct else 6)==t
  x=json.load(gzip.open(files[i]))
  for v in x['rows']:
   if v['method']in ('local','Sisyphus','rwAuto'):
    tt,ww,s=v['events'][-1];assert len(set(s))==len(s)==ww==t and all(sum(row[j-1]==49 for j in s)%2==0 for row in raw.splitlines())
  w.writerow([i,n,n*3//4,t,ct,b*1000,*[h[m]*1000 for m in ('local','rwAuto','Sisyphus')]])
