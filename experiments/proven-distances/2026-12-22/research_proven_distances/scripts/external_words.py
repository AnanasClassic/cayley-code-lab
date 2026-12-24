"""Read only stored witnesses from OTHER methods in precisely the same two public-to-project archives.
Existing events only, no method execution, no extrapolation to unsaved runs. Preserve the three-column scenario."""
from shared import *
from benchmark import P,W,rawinput
from collections import defaultdict, Counter
from metrics import METHODS,group
import gzip,tarfile,itertools

def other():
 with tarfile.open(W/'common-hist.tar')as z:
  pp={}
  for f in z:
   m=f.name.split('/')
   if len(m)!=3 or m[1]not in ['cyclic','high','fresh','regular','replay']or not f.name.endswith('.json.gz'):continue
   tag=m[1]
   if tag not in pp:
    p=z.extractfile('night15/'+tag+'/plan.json').read();assert p==(P/f'night15/{tag}/plan.json').read_bytes();pp[tag]=sha(p),json.loads(p)['H']
   v=json.loads(gzip.decompress(z.extractfile(f).read()));assert v['plan']==pp[tag][0]
   if v['method']in ('SUM','SUM8192','Sisyphus'):continue
   name=v['id'];yield name,v['method'],v['seed'],v['events'],f.name,pp[tag][1][name]['sha256']
 with tarfile.open(P/'classic15/common.tgz')as z:
  plan=z.extractfile('results/common48/plan.json').read();assert (P/'results/common48/plan.json').read_bytes()==plan;cm={x['id']:x['sha256']for x in json.load(open(P/'common48.json'))}
  for f in z:
   if not f.name.endswith('.json.gz'):continue
   v=json.loads(gzip.decompress(z.extractfile(f).read()));assert v['plan_sha']==sha(plan)
   for s in v['rows']:
    if s['method']not in ('SUM','Sisyphus'):yield v['name'],s['method'],v['seed'],s['events'],f.name,cm[v['name']]

def run():
 F=read(D/'evidence_status.csv');R={r['id']:r for r in F if r['panel']!='area26'};H={};seen=set();samples=Counter();counts=Counter();events=Counter();traces=[];bad=Counter();best={};imp=0;rows=defaultdict(list)
 for i,m,s,E,f,sh in other():
  assert (i,m,s)not in seen and i in R;seen.add((i,m,s));r=R[i];assert r['sha256']==sh;n=int(r['n']);sco=r['panel'];samples[sco,m]+=1
  if i not in H:
   raw=rawinput(r);assert sha(raw)==sh;H[i]=matrix(raw,n)
  ch=[]
  for t,w,S in E:
   if t>int(r['seconds']):continue
   assert 0<=t
   if not S:bad['no support']+=1;continue
   assert w==len(S)and orth(vec(S,n),H[i]);ch.append((w,t,S));events[sco,m]+=1
  if not ch:bad['no valid events']+=1;continue
  counts[sco,m]+=1;w,t,S=min(ch);assert w>=int(r['lower']);
  if r['label']:assert w>=int(r['label']),(r['id'],m,s,w,r['label'])
  p=r['parent'];U=int(r['upper']);rows[p].append(w)
  if w<U:imp+=1
  if p not in best or w<best[p]['external_word']:best[p]=dict(parent=p,panel=sco,id=i,n=n,k=r['k'],sha256=sh,method=m,seed=s,log=f,at_time=t,external_word=w,previous_U=U,new_U=min(w,U),improved=int(w<U),support=' '.join(map(str,sorted(S))))
 put(D/'external_witnesses.csv',sorted(best.values(),key=lambda r:r['parent']));put(A/'external_sources.csv',(dict(panel=p,method=m,runs=samples[p,m],events=events[p,m],usable=counts[p,m])for p,m in sorted(samples)))
 g=group(F,lambda r:r['parent']);new=[];R=read(A/'unresolved_groups.csv');summary=[];u=[];relations=Counter();impacts=[]
 for r in F:
  p=r['parent'];w=best[p]['new_U']if p in best else int(r['upper']);assert int(r['lower'])<=w<=int(r['upper']);changed=int(w<int(r['upper']));flag=int(w==int(r['lower'])and not r['exact']);relations['new_exact']+=flag;relations['fewer']+=changed
  new.append(dict(row=r['row'],id=r['id'],parent=p,lower=r['lower'],internal_U=r['upper'],augmented_U=w,tightened=changed,now_exact=int(w==int(r['lower'])),external_support_ref=p if p in best else ''))
 put(A/'upper_augmented.csv',new)
 for r in R:
  p=r['parent'];d=best[p]['new_U'] if p in best else int(r['upper']);r['U_after']=d;r['affects_after']=int(d==int(r['upper']));
 put(A/'influence_augmented.csv',R)
 for r in read(A/'sensitivity.csv'):
  sel=[q for q in R if (q['scope'],q['first'],q['second'])==(r['scope'],r['first'],r['second'])and q['affects_after']];x=[int(q['extra_hits_if_d_equals_U'])for q in sel];r['left']=len(x);r['new_low']=int(r['known_hit_difference'])+sum(min(z,0)for z in x);r['new_high']=int(r['known_hit_difference'])+sum(max(z,0)for z in x);summary.append(r)
 put(A/'sensitivity_augmented.csv',summary);assert relations['new_exact']==0
 for w in METHODS:
  lm=sum(int(r[w+'_label_hits'])for r in F if r['exact']);no=sum(int(r['starts'])if x['tightened']else int(r[w+'_better_word_known'])for r,x in zip(F,new));u.append(dict(method=w,yes=lm,no=no,unknown=2241-lm-no,hit_low=lm,hit_high=2241-no))
 put(A/'success_augmented.csv',u);q=dict(parents=len(best),reread=len(seen),usable=sum(counts.values()),events=sum(events.values()),other=bad,occurences_below_U=imp,tighter_parents=sum(r['improved']for r in best.values()),tighter_rows=relations['fewer'],new_exact=relations['new_exact'],by_panel=Counter(r['panel']for r in best.values()if r['improved']));dump(V/'external.json',q);print(q,summary[0],u)
if __name__=='__main__':run()
