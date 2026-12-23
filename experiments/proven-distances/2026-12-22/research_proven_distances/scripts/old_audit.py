"""Read frozen original source tables, reconstruction, v1 and pilot; never run third-party code."""
from shared import *
from collections import Counter,defaultdict
import itertools,ast,openpyxl
from database import grassl
OLD=first('*08*/Результаты/matrices.zip');V1=first('*14*/outputs/*/matrices-v1/open.zip');M1=V1.with_name('manifest.csv');PIL=first('*14*/outputs/*/pilot140-logs.zip')

def raw_orig(f):
 return [(tuple(map(int,b.splitlines()[0].split(','))),[int(r[::-1],2)for r in b.splitlines()[1:]])for b in (CACHE/f).read_text().strip().split('\n\n')]

def books():
 data={};summary=[];codes={p:g for p,g in raw_orig('websample')};tree=ast.parse((CACHE/'weblp').read_text());proto=ast.literal_eval(next(q for q in tree.body if getattr(q,'name','')=='LPCodes').body[0].value);designs={v['ell']*len(v['protograph'][0]):v for v in proto}
 for j in [1,2]:
  b=openpyxl.load_workbook(CACHE/f'web{j}.xlsx',read_only=True,data_only=True)
  def table(s):
   rows=[(i,x)for i,x in enumerate(b[s].values,1)if str(x[0]).startswith('[[')];assert len(set(x[0]for i,x in rows))==len(rows)
   return {x[0]:(i,x)for i,x in rows}
  a=table('analysis');mg=table('magma');rw=table('m4ri_RW');assert set(a)==set(mg)==set(rw)
  for key,(row,z)in a.items():
   n,k,d=map(int,key[2:-2].split(','));ri,ms=mg[key];wi,ws=rw[key];assert ms[3]==d;done=z[42]==1;original=(ms[8]or'');idx=[]
   for w,s in re.findall(r'found cw of W=(\d+): \[([0-9 ]+)\]',ws[8]or''):
    x=list(map(int,s.split()));assert len(x)==int(w)
    if int(w)==d:idx.append(x)
   assert idx,(j,key)
   if j==1:
    name='CT_'+str(n);matrix_source='GF2_sample.txt';g=codes[n,k,d];mat=None;proto_d=''
   else:
    spec=designs[n];name=spec['name'];e=spec['ell'];matrix_source='LPCodes / '+name;proto_d=spec.get('d');mat=[sum(1<<(j*e+(i-v)%e)for j,v in enumerate(r))for r in spec['protograph']for i in range(e)];g=None
   assert name not in data
   h=dict(workbook=j,analysis_row=row,magma_row=ri,rw_row=wi,id=name,n=n,k=k,d_in_key=d,d_in_protograph=proto_d,completed_AQ=int(done),log_chars=len(original),log_final=int('Final Results:'in original),log_last_255=int(len(original)==255),weight=ms[3],source=matrix_source,support_1based=' '.join(map(str,idx[0])))
   summary.append(h);data[name]=(h,idx[0],g,mat)
 put(D/'webster_trace.csv',summary);return data

def evidence_legacy():
 z=zipfile.ZipFile(OLD);manifest=json.loads(z.read('manifest.json'));cat=read(PROJ/'catalog.csv');wbooks=books();calgo=zipfile.ZipFile(CACHE/'acm994.zip');all_rows=[];words=[];Htab={};Gtab={};assert len(cat)==len(manifest)==150
 for t,r in zip(manifest,cat):
  i=t['id'];n,k,d=[t[v]for v in ('n','k','d_reference')];assert (i,n,k,d,t['source'])==(r['id'],int(r['n']),int(r['k']),int(r['d_exact_reported']or r['upper_only']),r['source'])
  G,H=[matrix(z.read(i+'/'+f+'.txt'),n)for f in ['G','H']];assert all(t[f+'_sha256']==sha(z.read(i+'/'+f+'.txt'))for f in ['G','H']);assert len(G)==len(rref(G,n))==k and len(H)==len(rref(H,n))==n-k and all(orth(x,H)for x in G)
  completed=0;has_final='';L,reason=basic_lower(H,n);U='';wcoord='';origin='';grade='';v=''
  if i.startswith('BZ_'):
   assert r['basis']=='Hernando';raw=calgo.read(t['member']).decode().splitlines();Gorig=re.sub(r'[\[\]\s]','',''.join(raw[1:]));assert len(Gorig)==k*n and G==[int(Gorig[j:j+n][::-1],2)for j in range(0,k*n,n)];assert t['member'].endswith(f'_{n}x{k}x{d}.in');origin='ACM994';grade='B1';v='table + mat_perf, no log';family='performance set'
  else:
   h,s,g,sp=wbooks[i];assert (n,k,d)==(h['n'],h['k'],h['d_in_key']);origin='Webster'+str(h['workbook']);assert bool(h['completed_AQ'])==t['reported_magma_completed']==(r['basis']=='Magma completed');completed=h['completed_AQ'];has_final=h['log_final'];family='CT'if g else 'QC-LDPC'
   assert (g==G if g else (sp==matrix(z.read(i+'/H_sparse.txt'),n)and rref(sp,n)==rref(H,n)))
   assert s==t['support_1_based'][0] and len(s)==d and orth(vec(s,n),H);U=d;wcoord=' '.join(map(str,s));grade='B1'if completed else ('C1'if L>1 else 'C3');v='completion(AQ)'if completed else 'witness only'
   if L==U:grade='A2'
  assert (not U or U>=L)and d>=L
  all_rows.append(dict(id=i,n=n,k=k,source=origin,family=family,declared=d,role=r['basis'],tier=grade,L=L,lower_reason=reason,U=U,upper_support=wcoord,g_hash=t['G_sha256'],h_hash=t['H_sha256'],space=chkhash(rref(H,n),n),magma_completed=completed,magma_log_final=has_final,trace=v))
  Htab[i]=H;Gtab[i]=G
 assert len(wbooks)==140;put(D/'catalog_audit.csv',all_rows);return all_rows,Htab,Gtab

def pilot(old,Htab):
 tab={r['id']:r for r in old};m1=read(M1);z=zipfile.ZipFile(V1);pilot=zipfile.ZipFile(PIL);hist=defaultdict(list);counts=Counter();runs=0;events=0;seen_legacy=[]
 for name in sorted(pilot.namelist()):
  if not name.endswith('.json'):continue
  q=json.loads(pilot.read(name))
  if 'groups'in q:assert q['seconds']==120;continue
  i=q['id'];H=Htab[i];t=tab[i];assert q['H']==t['h_hash'];prev=0;runs+=1
  for tm,w,S in q['events']:
   assert tm>=prev and len(S)==w and orth(vec(S,t['n']),H);prev=tm;events+=1
  hist[i].append((w,S));counts[q['m']]+=1
 assert len(hist)==140 and all(len(a)==9 for a in hist.values());out=[];ref=read(D/'benchmark.csv');by_hash={r['input_sha256']for r in ref};by_space={r['space_hash']for r in ref};arr=Counter()
 for r in m1:
  i=r['id'];n=int(r['n']);k=int(r['k']);p=r['panel'];fn=p+'/'+i+'.txt';v=tab.get(i);eq='';sid=''
  if fn in z.namelist():
   raw=z.read(fn);H=matrix(raw,n);assert sha(raw)==r['sha256'];B=rref(H,n);assert len(B)==n-k;sid=chkhash(B,n);arr[p]+=1
   if v:assert v['h_hash']==sha(raw) and v['space']==sid and int(r['target'])==v['declared'];eq='exact raw H+rowspace'
  if v and fn not in z.namelist():assert False
  U,S=min(hist[i])if i in hist else ('',[])
  out.append(dict(panel=p,id=i,n=n,k=k,family=r['family'],target=r['target'],legacy_type=r['target_type'],validated_status=v['tier']if v else 'not audited',sha256=r['sha256'],in_open_zip=int(bool(sid)),space=sid,also_frame_raw=int(r['sha256']in by_hash),also_frame_space=int(sid in by_space) if sid else '',catalog_identity=eq,pilot_U=U,pilot_support=' '.join(map(str,S)),pilot_runs=len(hist.get(i,[])),hits=sum(w==v['declared']for w,s in hist[i])if i in hist else ''))
 put(D/'v1_panel_audit.csv',out);rep=dict(manifest=len(m1),verified_open=dict(arr),raw_overlap=dict(Counter(r['panel']for r in out if r['also_frame_raw'])),space_overlap=dict(Counter(r['panel']for r in out if r['also_frame_space']==1)),verified_catalog=len([r for r in out if r['catalog_identity']]),pilot_runs=runs,events=events,method_runs=dict(counts),smaller_than_ref=[r['id']for r in out if r['pilot_U']and r['pilot_U']<int(r['target'])],equal=sum(bool(r['pilot_U'])and r['pilot_U']==int(r['target'])for r in out),tanner_hits=next(r['hits']for r in out if r['id']=='PK_31'))
 print('v1',rep);return rep

def product_checks(Htab):
 z=zipfile.ZipFile(PROJ/'codes.zip');N=1024;G=matrix(z.read('RM32x32/G.txt'),N);H=matrix(z.read('RM32x32/H.txt'),N);assert len(rref(H,N))==768 and len(rref(G,N))==256 and all(orth(w,H)for w in G)
 rm=[sum((x&mask==mask)<<x for x in range(32))for mask in range(32)if mask.bit_count()<=2];tensor=[sum(y<<(32*i)for i in range(32)if x>>i&1)for x in rm for y in rm];assert rref(G,N)==rref(tensor,N);assert len(rm)==16 and all(orth(w,rm)for w in rm)
 # Test the 10 project matrices vs d^perp = min(d1^perp,d2^perp).
 dif=[]
 for t in read(D/'benchmark.csv'):
  if (t['n'],t['k'])==('1024','256'):
   HH=matrix((first('*14*/work/study/night15/regular')/(t['id']+'.txt')).read_bytes(),1024);assert any(w.bit_count()==4 for w in HH);dif.append(t['id'])
 name='PK_31';rows=[list(map(int,s.split()))for s in z.read('Tanner155x155/H_indices.txt').splitlines()];base=rows[:93];assert len(rows)==2*93*155 and all(len(x)==5 for x in rows)
 for i in range(155):
  for j,r in enumerate(base):
   assert rows[93*i+j]==[155*i+x for x in r] and rows[155*93+93*i+j]==[155*(x-1)+i+1 for x in r]
 pkt=[vec(s,155)for s in base];assert rref(pkt,155)==rref(Htab[name],155)and len(rref(pkt,155))==91;assert pkt==matrix(zipfile.ZipFile(OLD).read(name+'/H_sparse.txt'),155)
 t=next(r for r in read(D/'catalog_audit.csv')if r['id']==name);U=list(map(int,t['upper_support'].split()));big=[155*(x-1)+y for x in U for y in U];Bset=set(big);assert len(Bset)==400 and all(sum(s in Bset for s in row)%2==0 for row in rows)
 # Lower bound from bipartite graph girth >=8, degree 3: check no length-4 or 6 cycles.
 nodes=[set(v)for v in base];links=defaultdict(set)
 for j,row in enumerate(nodes):
  for v in row:links[v].add(j)
 assert len(links)==155 and {len(s)for s in links.values()}=={3}
 for aa,bb in itertools.combinations(nodes,2):assert len(aa&bb)<=1
 for aa,bb,cc in itertools.combinations(nodes,3):assert not(aa&bb and bb&cc and cc&aa and not aa&bb&cc)
 assert all(len(s)%2==1 for s in links.values())
 return dict(RM=dict(n=1024,k=256,d=64,rank_H=768,rank_G=256,dual_d=8,space=chkhash(rref(G,N),N),target_disproved=dif),Tanner=dict(component=name,rank=91,n=155,k=64,girth_at_least=8,left_degree=3,L=6,U=20,product_n=24025,product_k=4096,full_rows=len(rows),L2=36,U2=400,component_support=U,product_support=big),same_cat=z.read('catalog.csv')==(PROJ/'catalog.csv').read_bytes(),same_coverage=z.read('coverage.csv')==(PROJ/'coverage.csv').read_bytes())

def run():
 old,H,G=evidence_legacy();print('cat',Counter(x['tier']for x in old),Counter(x['role']for x in old),Counter(x['magma_log_final']for x in old),[(r['id'],r['declared'])for r in old if r['tier']=='A2']);rep=pilot(old,H);audit=product_checks(H);dump(V/'examples.json',audit);print('product',len(audit['RM']['target_disproved']),audit['Tanner']['L2']);dump(V/'legacy_audit.json',rep)
if __name__=='__main__':run()
