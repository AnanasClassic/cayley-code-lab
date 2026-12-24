"""Local inputs are read only. GF(2) bit zero denotes the first coordinate in a row."""
from pathlib import Path
import hashlib,csv,json,zipfile,collections,re,random,math
ROOT=Path(__file__).resolve().parents[1];PROJ=ROOT.parent;M=PROJ/'Материалы'; CACHE=ROOT/'.work/cache';D=ROOT/'data'; A=ROOT/'analysis';V=ROOT/'verification'
def first(q):
 f=list(M.glob(q));assert len(f)==1,(q,f);return f[0]
def dump(p,data):p.write_text(json.dumps(data,ensure_ascii=False,indent=2,sort_keys=True)+'\n')
def put(p,rows,keys=None):
 rows=iter(rows);r=next(rows);keys=keys or list(r);p.parent.mkdir(parents=True,exist_ok=True)
 with p.open('w',encoding='utf-8-sig',newline='')as f:
  w=csv.DictWriter(f,fieldnames=keys,lineterminator='\n');w.writeheader();w.writerow(r);w.writerows(rows)
def read(p):
 with p.open(encoding='utf-8-sig',newline='')as f:return list(csv.DictReader(f))
def sha(x):return hashlib.sha256(x).hexdigest()
def digest(p):
 with p.open('rb') as f: return hashlib.file_digest(f,'sha256').hexdigest()
def rref(vec,n):
 # Unique echelon basis with greatest set bit as pivot, most significant first
 b={}
 for x in vec:
  assert 0<=x<1<<n
  while x and (i:=x.bit_length()-1) in b:x^=b[i]
  if x:b[x.bit_length()-1]=x
 idx=sorted(b)
 for i in idx:
  for j in idx:
   if j>i and (b[j]>>i)&1:b[j]^=b[i]
 return tuple(b[i]for i in reversed(idx))
def chkhash(B,n):return sha(n.to_bytes(4,'little')+b''.join(v.to_bytes((n+7)//8,'little') for v in B))
def matrix(raw,n):
 a=raw.splitlines();assert a and all(len(x)==n and not set(x).difference(b'01')for x in a);return [int(x[::-1],2)for x in a]
def support(x):return [i+1 for i in range(x.bit_length()) if x>>i&1]
def vec(S,n):
 assert len(set(S))==len(S) and S and min(S)>=1 and max(S)<=n
 return sum(1<<(j-1)for j in S)
def orth(x,H):return all((x&h).bit_count()%2==0 for h in H)
def rem(x,g):
 assert g>0
 while x.bit_length()>=g.bit_length():x^=g<<(x.bit_length()-g.bit_length())
 return x
def bin10(x,y):return min(9,10*x//y)
def colvec(H,n):return [sum(((h>>i)&1)<<j for j,h in enumerate(H))for i in range(n)]
def basic_lower(H,n):
 # Elementary column conditions, not an exhaustive distance computation.
 cols=colvec(H,n)
 if 0 in cols:return 1,'universal'
 if len(set(cols))<n:return 2,'nonzero_columns'
 if n<3:return 3,'distinct_nonzero_columns'
 # A common parity check rules out odd weights.
 p=(1<<n)-1
 for row in rref(H,n):
  if (p>>(row.bit_length()-1))&1:p^=row
 if p==0:return 4,'distinct_nonzero_columns+even'
 return 3,'distinct_nonzero_columns'
