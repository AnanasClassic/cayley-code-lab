"""Re-read archived witnesses (no executions) for the other two columns of the 16 December table."""
from shared import *
from benchmark import P,W,LONG,FRAME,rawinput
import gzip,tarfile,io,statistics
from collections import Counter,defaultdict

def records():
 with tarfile.open(W/'common-hist.tar')as z:
  pp={}
  for f in z:
   m=f.name.split('/')
   if len(m)!=3 or m[1]not in ['cyclic','high','fresh','regular','replay']or not m[2].endswith(('_SUM.json.gz','_SUM8192.json.gz','_Sisyphus.json.gz')):continue
   tag=m[1]
   if tag not in pp:
    p=z.extractfile('night15/'+tag+'/plan.json').read();assert p==(P/f'night15/{tag}/plan.json').read_bytes();pp[tag]=sha(p),json.loads(p)['H']
   v=json.loads(gzip.decompress(z.extractfile(f).read()));assert v['plan']==pp[tag][0]
   name=v['id'];yield name,v['method'].replace('SUM8192','SUM'),v['seed'],v['events'],f.name,pp[tag][1][name]['sha256']
 with tarfile.open(P/'classic15/common.tgz')as z:
  plan=z.extractfile('results/common48/plan.json').read();assert (P/'results/common48/plan.json').read_bytes()==plan;cm={x['id']:x['sha256']for x in json.load(open(P/'common48.json'))}
  for f in z:
   if not f.name.endswith('.json.gz'):continue
   v=json.loads(gzip.decompress(z.extractfile(f).read()));assert v['plan_sha']==sha(plan)
   for s in v['rows']:
    if s['method']in ('SUM','Sisyphus'):yield v['name'],s['method'],v['seed'],s['events'],f.name,cm[v['name']]
 z=zipfile.ZipFile(LONG)
 for f in z.namelist():
  if f.endswith('_Sisyphus.json.gz') and ('/bench/'in f or '/common/'in f):
   v=json.loads(gzip.decompress(z.read(f)));yield v['id'],v['method'],v['seed'],v['events'],f,v['sha']
 for f in sorted((W.parent/'vs/previous').glob('*_SUM.json.gz')):
  v=json.load(gzip.open(f));yield v['id'],v['method'],v['seed'],v['events'],f.name,v['sha']

def main():
 T=read(D/'benchmark.csv');R=read(FRAME);cmp=zipfile.ZipFile(first('*16*Отч*/outputs/Linear-comparison.zip'));assert cmp.read('Linear-by-matrix.csv')==FRAME.read_bytes();arr=list(csv.DictReader(cmp.read('Linear-vs-Sisyphus.csv').decode().splitlines()));ref={(x['id'],int(x['seed']),int(x['seconds'])):x for x in arr};assert len(ref)==len(arr)
 by=defaultdict(list);hits=defaultdict(list);methods=Counter();events=Counter();hs={};seen=set();outs=[];order=0
 for r in T:by[r['id']].append(r)
 for i,m,s,E,f,sh in records():
  assert (i,m,s)not in seen and i in by,(i,m,s);seen.add((i,m,s));b=by[i];n=int(b[0]['n']);tlimit=max(int(u['seconds'])for u in b);assert b[0]['input_sha256']==sh
  if i not in hs:hs[i]=matrix(rawinput(b[0]),n)
  H=hs[i];last=0;ch=[]
  for t,w,sup in E:
   if t>tlimit:continue
   assert 0<=last<=t and len(sup)==w and orth(vec(sup,n),H),(i,m,f,s,t,w);last=t;ch.append((t,w,sup));events[m]+=1
  methods[m]+=1
  for r in b:
   limit=int(r['seconds']);a=ref[i,int(s),limit];t,w,sup=min((d for d in ch if d[0]<=limit),key=lambda d:d[1]);assert w==int(a[m]),(i,m,limit,w,a[m]);hits[r['row'],m].append(w)
   outs.append(dict(row=r['row'],id=i,method=m,seconds=limit,seed=s,weight=w,at_time=t,support=' '.join(map(str,sorted(sup))),log=f))
  if sum(methods.values())%1000==0:print('checked',methods,events,flush=True)
 for s in read(D/'upper_witnesses.csv'):
  key=s['id'],int(s['seed']),int(s['seconds']);assert int(s['weight'])==int(ref[key]['Linear'])
 for r,v in zip(T,R):
  assert r['id']==v['id'];
  for m in ['SUM','Sisyphus']:
   q=hits[r['row'],m];assert len(q)==int(r['starts']) and abs(statistics.mean(q)-float(v[m]))<1e-8
 rep=dict(runs=methods,events=events,cutoffs_per_method=len(arr),rows_all_means_checked=len(T),independent_hardware=False);print(rep);put(D/'other_witnesses.csv',sorted(outs,key=lambda x:(int(x['row']),x['method'],int(x['seed']))));dump(V/'peers.json',rep)
if __name__=='__main__':main()
