"""One d per lineage. Compare resolutions, not performance or cost of algorithms."""
from shared import *
from collections import defaultdict, Counter
from fractions import Fraction
from itertools import combinations
from metrics import METHODS,group

def run():
 R=read(D/'evidence_status.csv');X=read(D/'upper_witnesses.csv')+read(D/'other_witnesses.csv');E=defaultdict(dict);M={r['row']:r for r in R};nondistinct=0
 for w in X:
  a=w.get('method','Linear');k=(w['row'],w['seed']);assert a not in E[k] and w['id']==M[k[0]]['id'];E[k][a]=int(w['weight'])
 assert len(E)==2241 and all(set(t)==set(METHODS)for t in E.values());U=defaultdict(dict);raw={}
 for (i,s),t in E.items():
  p=M[i]['parent'];u=min(t.values());U[p][i]=min(u,U[p].get(i,u));raw[i]=min(u,raw.get(i,u))
 S=group(R,lambda x:x['parent']);ids=group(R,lambda x:x['id']);panels=group(R,lambda x:x['panel']);same=0
 # Only non-overlapping cutoffs per underlying trajectory for the sensitivity versions.
 dic={'all_cutoffs':R,'longest':[max(v,key=lambda x:int(x['seconds']))for v in ids.values()],'shortest':[min(v,key=lambda x:int(x['seconds']))for v in ids.values()]}
 dic.update({'panel:'+a:t for a,t in panels.items()});spec=[];summary=[];ucheck=[]
 for scope,f in dic.items():
  keys=set(r['row']for r in f);fby=group(f,lambda x:x['parent']);go={r['row']:r for r in f};ff=[(i,t)for (i,s),t in E.items()if i in keys];gp=group(ff,lambda u:go[u[0]]['parent']);T=len(ff)
  for m in METHODS:
   for ub in ['row only','all related rows within scope','all archived rows']:
    no=sum(t[m]>(raw[i]if ub=='row only'else min(U[M[i]['parent']][a['row']]for a in fby[M[i]['parent']]) if ub=='all related rows within scope'else int(go[i]['upper']))for i,t in ff)
    ucheck.append(dict(scope=scope,method=m,source_of_U=ub,denom=T,not_minimum=no))
  for a,b in combinations(METHODS,2):
   x=[];cf=[];z=Counter();cft=Counter()
   for p,y in gp.items():
    g=fby[p];ref=S[p];upper=min(U[p].values());L=max(int(s['lower'])for s in ref);assert all(int(r['upper'])==upper for r in ref);ok=all(r['exact'] for r in ref);assert (L==upper)==ok
    h=sum((t[a]==upper)-(t[b]==upper)for i,t in y);u=sum((t[a]<t[b])-(t[a]>t[b])for i,t in y);cs=Counter('A'if t[a]<t[b]else'B'if t[b]<t[a]else'='for i,t in y);z+=cs
    if ok:cf.append(h)
    else:
     x.append(h)
     if h:
      cft[';'.join(sorted({r['panel']for r in g}))]+=1
      spec.append(dict(scope=scope,first=a,second=b,parent=p,family=g[0]['family'],panels=';'.join(sorted({r['panel'] for r in g})),n=g[0]['n'],k=g[0]['k'],rows=len(g),trials_per_method=len(y),extra_hits_if_d_equals_U=h,extra_hits_if_d_below_U=0,grade=g[0]['grade'],lower=L,upper=upper))
   summary.append(dict(scope=scope,first=a,second=b,rows=len(f),trials=T,parents=len(gp),unresolved_parents=len(x),influential_parents=sum(j!=0 for j in x),positive=sum(j>0 for j in x),negative=sum(j<0 for j in x),known_hit_difference=sum(cf),lower=sum(cf)+sum(min(0,j)for j in x),upper=sum(cf)+sum(max(0,j)for j in x),paired_lighter=z['A'],ties=z['='],paired_heavier=z['B'],distribution=json.dumps(cft,sort_keys=True)))
 put(A/'sensitivity.csv',summary);put(A/'unresolved_groups.csv',spec);put(A/'upper_sensitivity.csv',ucheck)
 # Share of the 16 Dec table which was created using earlier results rather than independent replication.
 print(summary[:6]);print('all parity repeated',[(s['panel'],s['id']) for s in R if int(s['upper_this_row'])<int(s['upper'])][:1]);print('different U',Counter(s['panel']for s in R if int(s['upper_this_row'])>int(s['upper'])))
if __name__=='__main__':run()
