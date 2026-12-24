"""Independent, standard-library validator of the delivered ZIP. No import from generator, no labels from papers.
Python 3.10+. Requires data/{controls.csv,controls_275.zip,benchmark.csv}.  Exit failure on any violation.
"""
from pathlib import Path
import hashlib,zipfile,csv,math,collections,json
BASE=Path(__file__).resolve().parents[1]
def read(file):
 with open(BASE/'data'/file,encoding='utf-8-sig',newline='')as f:return list(csv.DictReader(f))
def basis(rows):
 d={}
 for x in rows:
  while x:
   i=x&(-x)
   if i in d:x ^=d[i]
   else:d[i]=x;break
 return d

def mul2(a,b,F):
 x=0
 for j in range(b.bit_length()):
  if b&(1<<j):x ^=a<<j
 while x.bit_length()>=F.bit_length():x ^=F<<(x.bit_length()-F.bit_length())
 return x

def powers(m,F):
 # Exactly 2^m-1 different nonzero residues reached by X in the quotient ring => field.
 q=(1<<m);assert F.bit_length()==m+1;exp=[1];ln={1:0}
 for i in range(1,q-1):
  e=mul2(exp[-1],2,F);assert e not in ln and 0<e<q;ln[e]=i;exp.append(e)
 assert mul2(exp[-1],2,F)==1 and len(ln)==q-1;return exp,ln

def verify(r,raw,tables):
 n,k,d,m=(int(r[x])for x in ['n','k','d','field_m']);F=int(r['polynomial_hex'],16);assert 0<k<=n<=2**m and 0<d<=n and d&(d-1)==0
 B=(n+7)//8;assert hashlib.sha256(raw).hexdigest()==r['sha256'] and len(raw)==B*k
 G=[int.from_bytes(raw[i:i+B],'little')for i in range(0,len(raw),B)];assert all(x<1<<n for x in G) and sum(x.bit_count()for x in G)==int(r['ones']);assert min(x.bit_count()for x in G)>d
 # Row space membership certificate for a stated word. No computation of a minimum word.
 assert len(basis(G))==k and len(basis(G+[(1<<d)-1]))==k
 # Invertibility of nonzero residues is checked independently. Verify *every* exponent 0..d-2,
 # including those omitted by the binary Frobenius argument in the builder.
 if (m,F) not in tables:tables[m,F]=powers(m,F)
 exp,log=tables[m,F];Q=2**m-1;points=list(range(d))+sorted(range(d,Q+1),key=lambda j:hashlib.sha256(('shad-points-v2:%d:%d:%d'%(n,d,j)).encode()).digest())[:n-d]
 assert len(set(points))==n
 checks=[(1<<n)-1];cols=[0]*n
 for g in G:
  if g.bit_count()&1:raise AssertionError('not even')
  for i in range(n):cols[i]=(cols[i]<<1)|((g>>i)&1)
 assert 0 not in cols and len(set(cols))==n
 for e in range(1,d-1):
  u=[exp[log[x]*e%Q] if x else 0 for x in points];cnt=[0]*m
  for x,col in zip(u,cols):
   while x:
    h=x.bit_length()-1;cnt[h]^=col;x^=1<<h
  assert not any(cnt),(r['archive_member'],e)
  if e&1:
   for b in range(m):checks.append(int(''.join('1' if x>>b&1 else '0' for x in reversed(u)),2))
 assert int(r['ambient_K'])==n-len(basis(checks)) and len(checks)==int(r['check_rows'])
 return n,k,d

def main():
 if not __debug__:raise SystemExit('Do not use python -O')
 tables={};results=[];ss=read('controls.csv');ps={(int(v['n']),int(v['k']))for v in read('benchmark.csv')};p=BASE/'data'/'controls_275.zip'
 with zipfile.ZipFile(p)as z:
  assert z.testzip() is None and len(z.namelist())==len(ss)==len(set(z.namelist()))==len(ps)
  for i,r in enumerate(ss):
   results.append(verify(r,z.read(r['archive_member']),tables))
   if i%50==0:print('Verified',i+1,flush=True)
 assert {(i,j)for i,j,h in results}==ps
 out={'zip_sha256':hashlib.sha256(p.read_bytes()).hexdigest(),'pairs':len(ps),'all_moments_check_count':sum(d-1 for i,j,d in results),'d_counts':dict(collections.Counter(d for i,j,d in results)),'support':'full; all columns distinct','minimum':'word in rowspace + Vandermonde parity checks','checked_rows':sum(k for n,k,d in results)}
 print(out);(BASE/'verification'/'controls_audit.json').write_text(json.dumps(out,indent=2,sort_keys=True)+'\n')
if __name__=='__main__':main()
