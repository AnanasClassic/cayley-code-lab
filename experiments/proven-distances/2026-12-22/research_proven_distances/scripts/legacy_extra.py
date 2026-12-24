"""Historical evidence outside the 671-row frame; never touches SEALED inputs."""
from shared import *
from database import grassl
from repeated import small,dist
from old_audit import raw_orig
from collections import Counter,defaultdict
import itertools

def alist(name):
 f=(CACHE/name).read_text().splitlines();n,r=map(int,f[0].split());L=[list(map(int,t.split()))for t in f[4:]if t.strip()];assert len(L)==n+r
 H=[vec([i for i in a if i],n)for a in L[n:]];assert colvec(H,n)==[vec([i for i in a if i],r)for a in L[:n]];return H

def tanner(rep):
 T=alist('rpt_tanner');S=matrix(zipfile.ZipFile(first('*08*/Результаты/matrices.zip')).read('PK_31/H_sparse.txt'),155);pi=[31*(j//31)+(-j)%31 for j in range(155)];assert sorted(pi)==list(range(155));assert set(sum(1<<pi[j]for j in range(155)if h>>j&1)for h in S)==set(T)
 X=json.load(open(V/'examples.json'))['Tanner']['component_support'];new=[1+pi[x-1]for x in X];assert orth(vec(new,155),T);rep['tanner_rptu']=dict(perm_old_to_rptu0=pi,weight20_rptu1=sorted(new),sparse_rows_equal_after_permutation=True)

def published(rep):
 tab=[];E={};gr=grassl();cols=Counter();conf=[];counts=[];Eweb={};table={}
 for name in ['websample','websample32','websample64']:
  for (n,k,d),G in raw_orig(name):
   assert len(G)==k and all(x<1<<n for x in G);table[name,str(n)+'_'+str(k)]=n,k,d,G
 for pack,orig in [('ACM994','acm994.zip'),('ACM1033','cc')]:
  z=zipfile.ZipFile(CACHE/orig)
  for key in sorted(z.namelist()):
   if '/mat_'not in key or not key.endswith('.in'):continue
   m=re.search(r'(\d+)_(\d+)x(\d+)x(\d+|_)\.in$',key);idx,n,k,d=m.groups();n,k=int(n),int(k);d=int(d)if d!='_'else'';lines=z.read(key).decode().splitlines()
   if 'mat_guava'in key:bits=re.sub('[^01]','',''.join(lines).split('demo code')[0]);
   else:bits=re.sub(r'[\[\]\s]','',''.join(lines[1:]));assert list(map(int,lines[0].split()[:2]))==[k,n]
   assert len(bits)==k*n and set(bits)<=set('01'),(key,len(bits),n*k);G=[int(bits[j:j+n][::-1],2)for j in range(0,n*k,n)];table[pack,key]=n,k,d,G
 for (source,key),(n,k,d,G)in table.items():
  B=rref(G,n);sig=chkhash(B,n);ref=gr.get((n,k),('',''));original='file/key' if d else 'missing';audit='not verified';v=''
  if len(B)!=k:conf.append([source,key,'rank',k,len(B)])
  if d and len(B)==k:
   if not 1<=d<=min(g.bit_count()for g in G):conf.append([source,key,'generator',d,min(g.bit_count()for g in G)])
   if ref[1] and d>ref[1]:conf.append([source,key,'published upper D*',d,ref[1]])
   if k<=10:
    v=dist(small(G));audit='small match'if v==d else 'small mismatch'
    if v!=d:conf.append([source,key,'small',d,v])
  if sig in Eweb and d and Eweb[sig]and Eweb[sig]!=d:conf.append([source,key,'two labels',Eweb[sig],d])
  if d:Eweb[sig]=d
  tab.append(dict(collection=source,id=key,n=n,k=k,d_in_file=d,role=original,rank=len(B),G_space=sig,table_optimum_L=ref[0],table_optimum_U=ref[1],independent_d=v,audit=audit))
  if source=='ACM994' and '/mat_perf/'in key:E[Path(key).stem.split('_')[0]]=(n,k,d,G)
 put(D/'additional_collections.csv',tab)
 for source in sorted({r['collection']for r in tab}):
  A=[r for r in tab if r['collection']==source];s={r['G_space']for r in A};counts.append(dict(name=source,N=len(A),nk=len({(r['n'],r['k'])for r in A}),nkd=len({(r['n'],r['k'],r['d_in_file'])for r in A if r['d_in_file']}),spaces=len(s),full_rank=sum(r['rank']==r['k']for r in A),label=sum(bool(r['d_in_file'])for r in A),small=Counter(r['audit']for r in A),overlap={b:len(s&{r['G_space']for r in tab if r['collection']==b})for b in sorted({r['collection']for r in tab})if b!=source},range={k:[min(v),max(v)]for k in ['n','k','d_in_file']for v in [[r[k]for r in A if r[k]]] }))
 rep['other_sources']=counts;rep['problems']=conf;print('collections',[(r['name'],r['N'],r['spaces'])for r in counts],'flags',len(conf),conf[:5],flush=True);return E

def audit24(rep):
 z=zipfile.ZipFile(first('*12-02*/outputs/Random*zip'));rows=[];eq={};c=Counter()
 for r in csv.DictReader(z.read('distances.csv').decode().splitlines()):
  id=r['matrix'];p=f'bases/{id}/';raw=z.read('matrices/'+id+'.txt');H=matrix(raw,200);assert len(rref(H,200))==100;U=int(r['verified_upper']);v=int(r['verified_word_hex'],16);assert 0<v<2**200 and v.bit_count()==U and orth(v,H);k=int(r['proven_lower']);exact=r['status']=='exact';c[r['status']]+=1;assert k==(U if exact else 14);T=k-1
  idx=json.loads(z.read(p+'order.json'));assert sorted(idx)==list(range(200));C=colvec(H,200);last=8 if id=='H-111'else 6
  for l,P in [('A',idx),('B',idx[100:]+idx[:100])]:
   assert len(rref([C[j]for j in P[:100]],100))==100
   basis=[int(a)+int(b)*2**64 for a,b in (s.split()for s in z.read(p+l).splitlines())];assert len(basis)==100
   for j,x in enumerate(basis):
    assert 0<x<1<<100 and orth(sum(1<<P[b]for b in range(100)if x>>b&1)+(1<<P[100+j]),H)
   counts=z.read(p+l+'-1-6.log').splitlines()+(z.read(p+l+'-7-8.log').splitlines() if last==8 else []);assert len(counts)==last
   for j,line in enumerate(counts,1):
    a,w,s,t=line.split();assert int(a)==j and int(w)>T and int(s)==math.comb(100,j)
   for j in range(last+1,T//2+1):
    if l=='B'and 2*j==T:continue
    records=[z.read(f'exact/{id}/{l}-{j}-{b}.out').split() for b in range(3)];assert all(int(a)==j and int(b)==T and int(q)==0 for a,b,_,_,q,_ in records)
    assert sum(int(x[2])for x in records)==math.comb(j+3,3)and sum(int(x[3])for x in records)==math.comb(100,j)
  low,_=basic_lower(H,200);eid=sha(raw);eq[id]=eid,U,k;rows.append(dict(id=id,H_sha=eid,space=chkhash(rref(H,200),200),L_independent=low,U_verified=U,L_log=k,tier='B1-local' if exact else 'C1+log',status=r['status'],audit='witness, two bases, counters; not full replay',support=' '.join(map(str,support(v)))))
 assert len(rows)==24;rep['dense24']=dict(c);put(D/'random24.csv',rows);return eq

def legacy(rep,E,eq):
 z=zipfile.ZipFile(first('*12-02*/outputs/Linear*zip'));rows=[];t=read(D/'v1_panel_audit.csv');cmp={r['sha256']:r for r in t if r['panel']=='EXTRA31'};C={r['h_hash']:r for r in read(D/'catalog_audit.csv')};D102=read(D/'duplichan_v102_crosswalk.csv');codes={};cfg=json.loads(z.read('protocol.json'));verified=0;total=0;comparisons=[];B=defaultdict(list);eqv=[];spaceV1={r['space']:r for r in t if r['panel']=='EXTRA31'}
 for w in json.loads(z.read('cases.json')):
  n,k,d=w['n'],w['k'],w['d'];name=w['name'];raw=z.read(f'matrices/{name}.txt');H=matrix(raw,n);assert sha(raw)==w['sha256'];b=rref(H,n);assert len(b)==n-k;sig=chkhash(b,n);v=spaceV1.get(sig);codes[name]=(H,n);parent='';L,how=basic_lower(H,n);kind='C1';pair='';u0=n
  if w['kind']=='CALGO':
   N,K,dd,G=E[name];assert (n,k,d)==(N,K,dd)and all(orth(x,H)for x in G);parent='ACM994:'+name;kind='B1'if sha(raw)in C or name in ('mat014','mat015','mat016','mat017','mat025','mat020','mat021','mat022','mat023','mat024')else'B2'
  if w['kind']=='QR':
   p=n-1;c=next(x for x in D102 if x['n']==str(p)and x['k']==str(k));g=int(c['octal'],8);assert d==int(c['d'])+1 and d%2==0
   for a in range(1,p):
    if math.gcd(a,p)!=1:continue
    q=[sum(1<<((h*a)%p)for h in range(p)if (g<<j)>>h&1)+((g.bit_count()%2)<<p) for j in range(k)]
    if all(orth(x,H)for x in q):break
   else:raise AssertionError(name)
   pair=a;assert len(rref(q,n))==k;parent='D102:'+c['row102']+' parity extension';kind='B1-derived'
  if w['kind']=='MacKay':assert alist('mac204')==H==alist('rpt_mackay');parent='MacKay/RPTU';kind='B2'
  if w['kind']=='Synthetic':
   assert eq[name]==(sha(raw),d,d);parent='Random24';kind='B1-local';u0=d
  if v:assert v['target']==str(d or '')
  rows.append(dict(id=name,group=w['panel'],family=w['kind'],n=n,k=k,project_d=d or '',space=sig,h_sha256=sha(raw),id_v1=v['id']if v else '',exact_v1_raw=int(sha(raw)in cmp),origin=parent,multiplier=pair,source_level=kind,L=L,U=u0,verified_runs=0,hits='',support=''))
 for pname in ['development','external','new_dense']:
  seen=set()
  for s in z.read('results/'+pname+'.jsonl').splitlines():
   t=json.loads(s);name=t['case'];H,n=codes[name];triple=name,t['method'],t['seed'];assert triple not in seen;seen.add(triple);assert t['records'];prev=n+1
   for ev in t['records']:
    x=int(ev['word'],16);w=ev['w'];assert w==x.bit_count()<prev and 0<x<1<<n and orth(x,H);verified+=1;prev=w
   B[name].append((w,x));total+=1
 for row in rows:
  name=row['id'];R=B[name];assert len(R)==len(cfg['methods'])*cfg['starts'];U,x=min(R);d=row['project_d'];row['verified_runs']=len(R);row['U']=min(U,row['U']);row['hits']=sum(w==d for w,x in R)if d else '';assert row['L']<=row['U']and (not d or row['L']<=d<=row['U']);row['support']=' '.join(map(str,support(x)))if U==row['U']else 'see Random24'
 rep['legacy31']=dict(runs=total,events=verified,overlap_space=sum(bool(r['id_v1'])for r in rows),overlap_raw=sum(r['exact_v1_raw']for r in rows),grades=dict(Counter(r['source_level']for r in rows)),present=sum(bool(r['project_d'])for r in rows),matches=sum(r['project_d']==r['U']for r in rows));put(D/'legacy31.csv',rows);print(rep['legacy31'],flush=True)

def changes(rep):
 rows=[]
 for r in read(D/'duplichan_v102_crosswalk.csv'):
  if not r['row20dec']or r['divisor']==r['divisor20dec']:continue
  q=int(r['divisor20dec']);p=int(r['divisor']);g=int(r['octal'],8);k=int(r['k']);G=[g<<j for j in range(k)];count=0
  assert q==2*p
  for j in range(1,q.bit_length()):
   for sel in itertools.combinations(G,j):
    x=sel[0]
    for y in sel[1:]:x&=y
    assert (2**(j-1)*x.bit_count())%q==0;count+=1
  rows.append(dict(row102=r['row102'],n=r['n'],k=k,d=r['d'],old=p,new=q,verified_intersections=count))
 rep['stronger_D']=dict(rows=len(rows),checks=sum(r['verified_intersections']for r in rows));put(V/'divisor_changes.csv',rows)

def main():
 rep={};tanner(rep);E=published(rep);eq=audit24(rep);legacy(rep,E,eq);changes(rep);dump(V/'additional_audit.json',rep);print('dense',rep['dense24'],'D',rep['stronger_D'])
if __name__=='__main__':main()
