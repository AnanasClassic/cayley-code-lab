from collections import Counter,defaultdict
import csv,statistics,json
from pathlib import Path
C=Counter
table=defaultdict(dict)
for x in csv.DictReader(open("tables/matfit-runs.csv")):
    row=table[x['tag']];key=x['name'],int(x['seed']);assert key not in row
    row[key]=int(x['w'])
assert len(table)==60 and all(len(r)==288 for r in table.values())
def summary(a,b):
    A=table[a];B=table[b];d=defaultdict(int);sign=lambda x:(x>0)-(x<0)
    assert A.keys()==B.keys()
    for (i,s),w in A.items():d[i]+=w-B[i,s]
    assert len(d)==144
    u=C(sign(x)for x in d.values());v=C(sign(w-B[k])for k,w in A.items())
    return dict(ours=a,other=b,H=144,seeds=2,w=round(statistics.mean(A.values()),6),baseline=round(statistics.mean(B.values()),6),
      delta=round(sum(d.values())/len(A),6),wins=u[-1],losses=u[1],ties=u[0],wins_run=v[-1],losses_run=v[1],ties_run=v[0])
top=json.load(open("tables/matfit-winners.json"))
q=[summary(a,b)for a in ('local31','support11')for b in sorted(table)if a!=b]
with open('tables/matfit-vs-all.csv','w',newline='')as f:
 w=csv.DictWriter(f,fieldnames=q[0]);w.writeheader();w.writerows(q)
for x in q:
 if x['other']in [t[0]for t in top.values()]and x['ours']=='local31':print(list(x.values()))
