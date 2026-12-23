from mentor1838 import *
import pickle
meta={r['id']:r for r in json.load(open('common48.json'))}
reg={r['id']:int(r['distance']) for r in csv.DictReader(open(out/'regular34.csv'))}
entries=[]
for l,data in [('WEB171',D),('SCALE360',{i:[v]for i,v in S.items()}),('COMMON48',{i:[v]for i,v in C.items()})]:
 for i,arr in data.items():
  if l=='WEB171':g=H[i]['group'];typ='exact'if H[i]['exact']else 'upper'if H[i]['reference']else 'observed';target=H[i]['reference']
  if l=='SCALE360':
   _,f,n,k,_=i.split('-');g=f+' '+['','¼','½','¾'][4*int(k)//int(n)];target=reg.get(i);typ='exact'if target else 'observed'
  if l=='COMMON48':g=meta[i]['family'];target=None;typ='observed'
  target=target or min(v for a in arr for e in a.values()for t,v,_ in e if t<=120)
  for j,a in enumerate(arr):
   for m,e in a.items():
    hit0=next((t for t,v,_ in e if t<=120 and v<=target),None)
    entries.append((l,g,typ,i,j,m,target,hit0,best(a,m)))
pickle.dump(entries,open('../tmp/entries.pkl','wb'))
print(Counter(meta[i]['block'] for i in C),len(set(meta[i]['family']for i in C)))
