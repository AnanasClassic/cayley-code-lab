import json,gzip,glob,statistics as st,collections as c
A=[]
for f in glob.glob('../tmp/curves/results/scale360/*.json.gz'):
 x=json.load(gzip.open(f));_,g,n,k,_=x['name'].split('-');n=int(n)
 if x['seed']!=36122101 or 4*int(k)!=3*n:continue
 r={a['method']:a for a in x['rows']};e={m:[(t,w)for t,w,_ in u['events'] if t<=120]for m,u in r.items()}
 target=min(w for v in e.values() for t,w in v)
 route=next(t for t in r['local']['counts']['trace']if t[1]=='route')
 A.append((g,n,target,route[2],float(route[-1]),{m:next((t for t,w in v if w==target),999)for m,v in e.items()},e,x['name']))
for g in ['regular','dense']:
 for n in [96,144,216,324,488,732,0]:
  z=[r for r in A if r[0]==g and r[1]in ([n]if n else range(1000))]
  print(g,n,dict(c.Counter(t[2]for t in z)),set(t[3][:5]for t in z),round(st.median(t[4]for t in z)*1000,2),[(sum(t[5][m]<121 for t in z),round(st.median(t[5][m]for t in z)*1000,2),round(st.mean(t[6][m][-1][1] for t in z),2))for m in ['local','rwAuto','Sisyphus']])
  if not n:print('before',[(m,sum(t[5][m]<t[4] for t in z),sum(t[5][m]<t[5]['local']for t in z))for m in ['rwAuto','Sisyphus']])
