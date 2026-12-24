from full14 import *
import csv,numpy as np
def load(l):
 d=P('../tmp/mentor1838/results',l);_,p,h=getplan(l)
 sha=digest((d/'plan.json').read_bytes());assert sha==digest(P('results',l,'plan.json').read_bytes())
 D=defaultdict(dict);n=0
 for f in sorted(d.glob('*.json.gz')):
  x=json.load(gzip.open(f));i,s,o=p['groups'][int(f.name.split('.')[0])]
  assert (i,s,sha)==(x['name'],x['seed'],x['plan_sha'])
  rows=x['rows'];assert [v['method']for v in rows]==o
  b=P(p['input'],i+'.txt').read_bytes()
  for r in rows:verify(h[i],b,r['events'],r['wall'])
  D[s][i]={r['method']:r['events']for r in rows}
 print(l,{k:len(v)for k,v in D.items()})
 return [D[s]for s in p['seeds']]
S,T,_=load('scale360');C,B=load('common48')
def sub(A,g):return {i:a for i,a in A.items()if g in i}
ext=['QDistEvol','QDistRndMW','Sisyphus','rwAuto','rw0','rw5','BP-OSD']
def cmp(A,m,u,t=120):
 v=[best(a,u,t)-best(a,m,t)for a in A.values()if best(a,u,t)and best(a,m,t)]
 return (sum(x>0 for x in v),v.count(0),sum(x<0 for x in v),round(st.mean(v),3))if v else ()
if __name__=='__main__':
 for tag,A in [('all',S),('dense',sub(S,'dense')),('reg',sub(S,'regular')),('common',C),('rep',T)]:
  print(tag,[(u,cmp(A,'SUM',u))for u in ext+['local','MLP']])
  print('local',[(u,cmp(A,'local',u))for u in ['QDistEvol','rwAuto','Sisyphus','part','support']])
 print('matched1',[(u,cmp({i:S[i]for i in T},'SUM',u))for u in ext])
 for u in ext+['rwA0','local','MLP']:
  arr=[sum(best(a,u)-best(a,'SUM')for a in v)for v in D.values()]
  print(u,sum(x>0 for x in arr),arr.count(0),sum(x<0 for x in arr),round(st.mean(arr)/3,3))
