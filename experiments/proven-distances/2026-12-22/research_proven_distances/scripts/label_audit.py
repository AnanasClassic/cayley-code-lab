"""Final evidence table. Distinguish source assert, independently derived bounds, and instance identity.
The declared d and method results are never used as lower bounds. No distance solver is called.
"""
from shared import *
from benchmark import rawinput
from collections import Counter,defaultdict
import statistics

def two_errors(H,n):
 from itertools import combinations
 S=colvec(H,n)
 syndromes={0,*S};syndromes.update(a^b for a,b in combinations(S,2))
 return len(syndromes)==1+n+n*(n-1)//2

def do():
 T=read(D/'benchmark.csv');cy={r['row102']:r for r in read(D/'cyclic_bounds.csv')};cert=json.load(open(D/'structural_certificates.json'));Results=defaultdict(list);eq=defaultdict(list);ctrl={(r['n'],r['k']):r for r in read(D/'controls.csv')};zc=zipfile.ZipFile(D/'controls_275.zip');ordered=[];stats=[]
 for r in read(D/'upper_witnesses.csv')+read(D/'other_witnesses.csv'):
  m=r.get('method','Linear');r['method']=m;Results[r['row']].append(r)
 for r in T:
  v=Results[r['row']];assert all(x['id']==r['id']for x in v);eq[r['parent']]+=v
  assert len(v)==int(r['starts'])*3
 method=['Linear','SUM','Sisyphus'];cross=Counter();equality=Counter();G={};meta=[];packet={};used=set();witnesses=[];status_sum=Counter()
 for r in T:
  n,k,L=map(int,(r['n'],r['k'],r['L']));p=r['parent'];rid=r['row'];i=r['id'];label=int(r['d_label'])if r['d_label']else None;lower=r['lower_reason'];src='D102' if r['source_row'] else '';srctier='B1'if src else '';z=cert.get(i,{});archive=Results[rid];U=min(int(q['weight'])for q in eq[p]);Uw=min(int(q['weight'])for q in archive);B=1
  if z.get('type')=='shortened_BCH':
   m=z['m'];n0=2**m-1;roots={(a*2**j)%n0 for a in range(1,2*z['t']+1) for j in range(m)}
   d0=next(i for i in range(1,n0) if i not in roots);L=max(L,d0);lower='BCH shortening + Frobenius'
  if src:
   t=cy[r['source_row']];assert (t['n'],t['k'])==(r['n'],r['k']);B=int(t['verified_divisor']);b=int(t['L']);assert b>=L or int(t['ht'])<4;L=max(L,b);lower=('BCH' if t['height']=='1'else 'HT')+(' + weight modulus' if b>int(t['ht'])else '');z=dict(**z,**{a:int(t[a])for a in ['alpha','field_modulus','width','height','first','step','step2']},g_octal=t['g_octal'])
  raw=rawinput(r);H=matrix(raw,n);assert sha(raw)==r['input_sha256'];ss=ctrl[r['n'],r['k']];dc=int(ss['d']);u=(n+7)//8;piece=zc.read(ss['archive_member']);g0=int.from_bytes(piece[:u],'little');fixed=not orth(g0,H)
  if not fixed:fixed=any(not orth(int.from_bytes(piece[i:i+u],'little'),H)for i in range(u,len(piece),u))
  assert fixed,'check actual space equality';parity='unknown';even_cert=any(int(q['weight'])%2 for q in eq[p]);odd=even_cert
  # In particular, if a code contains an odd word it cannot be equivalent to an even code.
  if r['panel']=='area26' or not src:
   if not odd:
    basis={}
    for h in H:
     while h and h.bit_length() in basis:h^=basis[h.bit_length()]
     if h:basis[h.bit_length()]=h
    y=(1<<n)-1
    while y and y.bit_length() in basis:y^=basis[y.bit_length()]
    odd=bool(y)
  else:odd=B==1
  if not odd:B=max(B,2)
  # area26 previously used a deliberately conservative L=1. Use the same elementary column test everywhere.
  if r['panel']=='area26':
   cols=[int(bytes(b),2)for b in zip(*raw.splitlines())];assert 0 not in cols and len(set(cols))==n;L=3;lower='distinct_nonzero_columns';assert odd
  if L<U and U in (5,6) and two_errors(H,n):L=5;lower='packing radius 2';z={'type':'packing2'}
  if B>1 and L%B:L=L+B-L%B;lower+=' + parity'
  if label is not None:assert L<=label<=U
  assert L<=U<=Uw;goal=L if L==U else label;grade='A2'if L==U else ('B1'if src else ('C1'if L>1 else 'C3'))
  if L==U:
   assert U==Uw
   if not z:z={'type':'columns'}
   assert z['type']in ['columns','packing2','cyclic','product','punctured_RM','shortened_BCH'];q=next(t for t in archive if t['method']=='SUM'and int(t['weight'])==U)
   pp=dict(row=int(rid),id=i,n=n,k=k,d=U,input_sha256=sha(raw),proof=z,source='SUM',seed=int(q['seed']),support=list(map(int,q['support'].split())))
   packet['H/'+i+'.txt']=raw;meta.append(pp)
  # Verify whether a word heavier than dc is a contradiction, NO. Only U<dc, L>dc, a modulus or an invariant can refute.
  outside=not L<=dc<=U or dc%B!=0;different=outside or odd
  t=dict(row=rid,panel=r['panel'],id=i,parent=p,seconds=r['seconds'],starts=r['starts'],family=r['lineage'],n=n,k=k,redundancy=n-k,rate=k/n,density=r['density'],sha256=r['input_sha256'],space=r['space_hash'],source=src,source_row102=r['source_row'],source_tier=srctier,source_claim=label if src else '',lower=L,upper=U,upper_this_row=Uw,lower_basis=lower,weight_multiple=B,exact=L if L==U else '',label=goal or '',label_delta=goal/n if goal else '',grade=grade,contains_odd=int(odd),control_d=dc,control_d_excluded=int(outside),control_space_diff_fixed=int(fixed),inequivalence_by_distance_or_parity=int(different),certificate='original_exact.zip' if L==U else '')
  for method_name in method:
   values=[int(q['weight'])for q in archive if q['method']==method_name];assert len(values)==int(r['starts']);
   t[method_name+'_mean']=statistics.mean(values);t[method_name+'_label_hits']=values.count(goal)if goal else '';t[method_name+'_better_word_known']=sum(a>U for a in values);t[method_name+'_weight_ub']=min(values)
  status_sum[grade]+=1;ordered.append(t)
 packet['certificates.json']=json.dumps(meta,sort_keys=True,ensure_ascii=False,indent=2).encode()+b'\n'
 packet['README.txt']=('SHA-256 is for the raw H in the project. Text rows, GF(2), left to right. Support = 1-based positions. '+
  'In the product and cyclic certificates, pi or perm maps standard positions to the archived H, 0-based. '+
  'One existing SUM witness per matrix. Control artifacts only; not a new held-out set. '+
  'Cyclic parameters: Scott Duplichan, Zenodo 24792742. The archived H and runs come from local project files. '+
  'Use scripts/verify_originals.py; do not use Python -O.\n').encode()
 with zipfile.ZipFile(D/'original_exact.zip','w')as z:
  for name,raw in sorted(packet.items()):
   info=zipfile.ZipInfo(name,(2026,12,22,0,0,0));info.create_system=3;info.external_attr=0o644<<16;z.writestr(info,raw,compress_type=zipfile.ZIP_DEFLATED)
 put(D/'evidence_status.csv',ordered)
 # Derive the final catalog tier only after inclusion of the full small control layer.
 catalog=read(D/'catalog_audit.csv');small={r['id']:r for r in read(D/'small_spectra.csv')if r['source']=='CAT'};extra={r['id_v1']:r for r in read(D/'legacy31.csv')};v1=read(D/'v1_panel_audit.csv');et={r['id']:r for r in ordered if r['panel']=='v1/common48'};ex={r['id']:r for r in read(D/'legacy31.csv')}
 for r in catalog:
  reason=r['lower_reason'];grade=r['tier'];L=r['L'];U=r['U'];sup=r['upper_support'];d=r['declared'];source='B1' if r['role']!='word only'else 'U-report'
  if r['id']in small:assert small[r['id']]['d']==d;L=U=d;grade='A2';reason='full spectrum, k<=10'
  if r['id']in extra:
   s=extra[r['id']];assert s['space']==r['space']and int(s['U'])==int(d);U=d;sup=s['support']
  if U in ('5','6') and int(L)<int(U):
   from old_audit import OLD
   n=int(r['n']);H=matrix(zipfile.ZipFile(OLD).read(r['id']+'/H.txt'),n)
   if two_errors(H,n):
    L='6' if len(rref(H+[(1<<n)-1],n))==len(H) else '5';reason='packing radius 2'+(' + parity' if L=='6' else '');assert L==U;grade='A2'
  if r['id']=='PK_31':L='6';reason='degree 3 and girth >= 8'
  r.update(final=grade,proved_L=L,proved_U=U,proof=reason,checked_support=sup,source_tier=source)
 put(D/'catalog_final.csv',catalog);cat={r['id']:r for r in catalog}
 for r in v1:
  i=r['id'];p=r['panel'];r['audited']='no label audit';r['proved_L']='';r['proved_U']=''
  if i in cat:s=cat[i];r.update(audited=s['final'],proved_L=s['proved_L'],proved_U=s['proved_U'])
  elif p=='EXTRA31':s=extra[i];r.update(audited=s['source_level'],proved_L=s['L'],proved_U=s['U'])
  elif p=='COMMON48':s=et[i];assert s['space']==r['space'];r.update(audited=s['grade'],proved_L=s['lower'],proved_U=s['upper'])
  elif p=='SEALED':r['audited']='unopened'
 put(D/'v1_final.csv',v1);print('final',status_sum,'old',Counter(v['final']for v in catalog),'levels',Counter(v['audited']for v in v1));print('ctrl',Counter((r['contains_odd'],r['control_d_excluded'])for r in ordered))
if __name__=='__main__':do()
