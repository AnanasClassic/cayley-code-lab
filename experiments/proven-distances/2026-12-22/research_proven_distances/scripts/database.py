"""Audit the two dated, public cyclic code data releases. No execution of vendor programs."""
from shared import *
from collections import Counter,defaultdict
import sys
pat=re.compile(rb'\[(\d+), (\d+), (\d+)\] poly=([0-7]+) weight divisor=(\d+)')
def grassl():
 q={}
 for line in (CACHE/'grasslTable.txt').read_text().splitlines():
  x=line.split()
  if not x or not x[0].isdigit():continue
  n=int(x[0]);assert len(x)==n+1,(n,x[-3:]);
  for k,s in enumerate(x[1:],1):
   z=list(map(int,s.split('-')));q[n,k]=(min(z),max(z))
 assert q[255,140]==(30,48);return q
def old():
 data=[]
 for i,s in enumerate((CACHE/'cyclicCodeDatabase.txt').read_bytes().splitlines(),1):
  n,k,d,p,Dv=pat.fullmatch(s).groups();g=int(p,8);n,k,d,Dv=map(int,(n,k,d,Dv));assert g&1 and g.bit_length()==n-k+1 and not rem((1<<n)|1,g);assert d%Dv==0 and 1<=d<=g.bit_count();data.append((i,n,k,d,g,Dv))
 return data
def cases():
 grass=grassl();assert (CACHE/'grasslTable.txt').read_bytes()==(CACHE/'114/grasslTable.txt').read_bytes();cases=[];cols=[]
 for rev,sub in [('102',''),('114','114/')]:
  t=(CACHE/(sub+'construct.g')).read_text().split('CCCells := [')[-1];rec={}
  for r,n,k,d in re.findall(r'^    \[R(\d+), (\d+), (\d+), (\d+)\]',t,re.M):
   n,k,d=map(int,(n,k,d));L,U=grass[n,k];assert L<d<=U and (n,k)not in rec
   rec[n,k]=d;cols.append(dict(release=rev,result='R'+r,n=n,k=k,published_bound=d,historical_L=L,historical_U=U,gain=d-L))
  cases.append(rec)
 put(D/'construction_bounds.csv',cols)
 return dict(source_rows=[len(z)for z in cases],changed=[(*p,y,cases[1].get(p))for p,y in cases[0].items()if cases[1].get(p)!=y],extra=len(set(cases[1])-set(cases[0])),max_gain=[max(v-grass[p][0]for p,v in z.items())for z in cases],range_n=[(min(i[0]for i in z),max(i[0]for i in z))for z in cases])
def statistics(code,counts,Dv,grass):
 nn=Counter();nk=Counter();gaps=Counter();over=set();ret={}
 for (n,k,d),m in counts.items():
  nn[n]+=m;nk[n,k]+=m
  if (n,k)in grass:
   L,U=grass[n,k];assert d<=U;v=d-L;gaps['3to4' if v>2 else '1to2' if v>0 else '0' if v==0 else '-1to-2' if v>=-2 else '<=-3']+=m
   if v>0:over.add((n,k))
 for i,x in enumerate('nkd'):
  r=[t[i]for t in counts];ret[x]=[min(r),max(r)]
 ret.update(rows=sum(counts.values()),lengths=len(nn),nk=len(nk),nkd=len(counts),divisors=dict(Dv),gap=dict(gaps),exceeds_cells=len(over),exceeds_lengths=sorted({n for n,k in over}),cells_many_d=sum(1 for v in Counter(x[:2]for x in counts).values()if v>1),n_freq=dict(nn),even=sum(f for n,f in nn.items()if n%2==0),largest_cell=[(*p,i)for p,i in nk.most_common(3)],through253=sum(i for n,i in nn.items()if n<=253),nkthrough253=len([p for p in nk if p[0]<=253]))
 print(code,{k:v for k,v in ret.items()if k!='n_freq'},flush=True);return ret

def coverage(cnt,grass):
 C=defaultdict(Counter)
 for (n,k,d),m in cnt.items():C[n,k][d]+=m
 lines=(CACHE/'15m/coverage.txt').read_text().splitlines();whole=[];parts=0;diff=Counter();gaps=[]
 for line in lines:
  if not line.startswith('# cell'):continue
  if 'part 'in line:parts+=1;continue
  mt=re.match(r'# cell \[(\d+), (\d+)\] complete for d >= (\d+) \((\d+) class(?:es)? with d >= (\d+); (\d+) of (\d+) class(?:es)? listed\)',line);assert mt,line
  n,k,t,z,w,l,u=map(int,mt.groups());assert t==w;ar=C[n,k];assert sum(ar.values())==l and sum(a for d,a in ar.items()if d>=t)==z,(line,ar);assert l<=u
  whole.append((n,k,t,z,l,u));
  if n==255 and t>2:
   diff[t-grass[n,k][0]]+=1
   if t>max(grass[n,k][0],max(ar,default=0))+1:gaps.append(k)
 put(D/'coverage_thresholds.csv',(dict(n=n,k=k,threshold=t,at_or_above=z,listed=l,total_reported=u)for n,k,t,z,l,u in whole));return dict(whole=len(whole),parts_skipped=parts,threshold255=dict(diff),inconclusive255=gaps,full255=sum(n==255 and t==2 for n,k,t,*_ in whole),cells_not_listed=[(*p,sum(a.values()))for p,a in C.items()if p not in {(n,k)for n,k,*_ in whole}] if False else sorted(set(C)-set(x[:2]for x in whole)))

def run():
 grass=grassl();v=old();s1=Counter((n,k,d)for i,n,k,d,g,a in v);refs={(n,g):(k,d,i,a)for i,n,k,d,g,a in v};assert len(v)==len(refs)
 report=dict(construction=cases(),v102=statistics('v102',s1,Counter(x[-1] for x in v),grass));print(report['construction'],flush=True)
 arc=CACHE/'15m/cyclicCodeDatabase-2026-12-20.zip';assert digest(arc)==(CACHE/'15m/SHA256SUMS.txt').read_text().split()[0]
 z=zipfile.ZipFile(arc);assert z.read('coverage.txt')==(CACHE/'15m/coverage.txt').read_bytes()
 s2=Counter();Dv=Counter();sha2=hashlib.sha256();oldmap={};divdiff=0;prev=None;bad_order=0;checks=0;seen=set();prevnk=None;cellcount=0
 # Verify x^n+1 divisibility on all rows, not only the old archive.
 with z.open('cyclicCodeDatabase.txt')as f:
  for j,line in enumerate(f,1):
   sha2.update(line);mt=pat.fullmatch(line.rstrip());assert mt,j
   n,k,d,p,a=mt.groups();g=int(p,8);n,k,d,a=int(n),int(k),int(d),int(a);assert 0<k<n and g&1 and g.bit_length()==n-k+1 and d%a==0 and 1<=d<=g.bit_count(),j
   assert rem((1<<n)|1,g)==0,(j,n,k,g);checks+=1
   if (n,k)!=prevnk:
    seen=set();prevnk=(n,k);cellcount+=1
   assert g not in seen;seen.add(g)
   if prev is not None and (n,k,d,g)<=prev:bad_order+=1
   prev=(n,k,d,g);s2[n,k,d]+=1;Dv[a]+=1
   item=refs.get((n,g))
   if item:
    k1,d1,i,a1=item;assert (k1,d1)==(k,d);oldmap[i]=(j,a);divdiff+=int(a1!=a)
   if j%2000000==0:print('checked',j,flush=True)
 assert cellcount==len({x[:2]for x in s2});assert sha2.hexdigest()in (CACHE/'15m/README.md').read_text()
 report['v114']=statistics('database20dec',s2,Dv,grass);report['sweep']=dict(matched_old=len(oldmap),same_n_g_different_D=divdiff,sha256=sha2.hexdigest(),divisibility=checks,order_breaks=bad_order);print(report['sweep'],flush=True)
 put(D/'duplichan_v102_crosswalk.csv',(dict(row102=i,n=n,k=k,d=d,octal=oct(g)[2:],divisor=a,row20dec=oldmap.get(i,('',''))[0],divisor20dec=oldmap.get(i,('',''))[1])for i,n,k,d,g,a in v))
 put(D/'duplichan_parameters.csv',(dict(source=src,n=n,k=k,d_reported=d,rows=s[n,k,d])for src,s in [('D102',s1),('D20',s2)] for n,k,d in sorted(s)))
 report['coverage']=coverage(s2,grass);print({a:b if a!='cells_not_listed'else len(b)for a,b in report['coverage'].items()});dump(V/'database_audit.json',report)
if __name__=='__main__':run()
