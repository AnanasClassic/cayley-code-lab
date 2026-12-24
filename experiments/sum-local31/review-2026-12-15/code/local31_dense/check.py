"""Offline fixed-work comparisons on dense H and independent parity checks."""
from pathlib import Path as P
import json, gzip, csv, hashlib, sys, subprocess as sp, os, tempfile, time
def sha(b):return hashlib.sha256(b).hexdigest()
def verify(data,events):
 R=[int(r[::-1],2)for r in data.splitlines()];prev=len(data.splitlines()[0])+1;last=0
 for t,w,c in events:
  assert last<=t and 0<w==len(c)==len(set(c))<prev
  assert 1<=min(c)<=max(c)<=len(data.splitlines()[0])
  x=sum(1<<(j-1)for j in c)
  assert not any((x&r).bit_count()%2 for r in R)
  last=t;prev=w
 assert last>0
def run(exe,H,mode,seed,count):
 p=sp.run([str(exe.resolve()),str(H),mode,str(seed),'180','0',str(count)],env={**os.environ,'VALIDATE':'1'},capture_output=True,text=True,timeout=210)
 assert not p.returncode,(H,p.stderr[-500:],p.stdout[-260:])
 lines=[s.split()for s in p.stdout.splitlines()if s]
 ev=[(float(a[1]),int(a[2]),tuple(map(int,a[3:])))for a in lines if a[0]=='W']
 stats=next(a for a in lines if a[0]=='S');assert int(stats[1])==count
 route=next(a[2] for a in lines if a[:2]==['F','route'])
 assert route[0]in 'bj'
 return ev,route,stats[1:-1]
def check(study,exe,which='all'):
 old=study/'build/geosearch'
 mode=json.loads((study/'night15/dense/plan.json').read_bytes())['methods']['local'][1]
 tests=[]
 if which in ('all','small'):
  for n in [488,732,864,1024]:
   for rate in [1,2,3]:
    k=n*rate//4
    p=study/('scaleH/scale1-dense-%d-%d-00.txt'%(n,k)if n<800 else 'night15/dense/dense-%d-%d-0.txt'%(n,k))
    for s in (155503,155504):tests.append((p,n,k,s,32,None))
 pl=json.loads((study/'length15/largedense/plan.json').read_bytes())
 if which!='small':
  for i,h in pl['H'].items():
   if which=='stress'and (h['n']!=4096 or i[-1]!='0'):continue
   tests.append((study/'length15/largedense'/(i+'.txt.gz'),h['n'],h['k'],155503,2,h['sha256']))
 print('matrix,seed,n,k,passes,branch,events,last_weight,reference,elapsed')
 with tempfile.TemporaryDirectory()as tmp:
  for p,n,k,s,count,digest in tests:
   since=time.monotonic()
   data=p.read_bytes()
   if digest:
    data=gzip.decompress(data);assert sha(data)==digest
   hfile=P(tmp)/'H.txt';hfile.write_bytes(data)
   a,branch,stats=run(exe,hfile,'local31-dense',s,count)
   verify(data,a)
   if n<=1024:
    b,route,ref=run(old,hfile,mode,s,count)
    assert branch==route and stats==ref and [v[1:]for v in a]==[v[1:]for v in b],(p,s,route,branch,stats,ref)
   else:
    assert branch[0]==('j' if 2*k==n else 'b')
   print(','.join(map(str,[p.name.split('.')[0],s,n,k,count,branch[0],len(a),a[-1][1],'identical' if n<=1024 else 'validated',round(time.monotonic()-since,3)])),flush=True)
if __name__=='__main__':
 check(P(sys.argv[1]),P(sys.argv[2]),sys.argv[3] if len(sys.argv)>3 else 'all')
