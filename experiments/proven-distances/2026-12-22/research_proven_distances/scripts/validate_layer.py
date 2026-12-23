"""Independent second pass. Reverse filtration via the check polynomial, not successive gcds of g.
Standard library only. Does not read the component d column when deriving bounds. Offsets in
strict_mask.bin: row j (1 based) is bit (j-1)%8, low bit first, of byte (j-1)//8.
"""
from pathlib import Path
import zipfile,math,hashlib,csv,collections,json,time
root=Path(__file__).resolve().parents[1];vd=root/'verification';data=root/'data';cache=root/'.work/cache'

def div(x,y):
 assert y
 q=0;z=y.bit_length()
 while x.bit_length()>=z:
  m=x.bit_length()-z;q+=2**m;x^=y<<m
 return q,x

def polyquo(x,y):
 q,r=div(x,y);assert not r;return q

def remainder(x,y):
 h=y.bit_length()
 while x.bit_length()>=h:x^=y<<(x.bit_length()-h)
 return x

def gcd(a,b):
 while b:a,b=b,remainder(a,b)
 return a

def weights(g,k):
 assert 0<k<=10 and g>0
 v=[0]
 for i in range(k):v.extend([x^(g<<i)for x in v])
 assert len(set(v))==2**k
 return min(x.bit_count()for x in v[1:])

def bound(m,a):
 f=(1<<m)|1;assert not remainder(f,a);k=m+1-a.bit_length()
 if a==1:return (1,1)
 if k==0:return (4096,4096)
 if k<=10:
  d=weights(a,k);return (d,d)
 # test distinctness of syndromes of coordinate units directly
 s={remainder(1<<j,a)for j in range(m)};assert 0 not in s
 if len(s)<m:return (2,2)
 return (3 if a.bit_count()&1 else 4,a.bit_count())

def classes(m,anc,contributors):
 f=(1<<m)|1;B={1:(1,1),f:(4096,4096)}
 for a in anc:
  L,U=bound(m,a);assert a not in B
  T=[i for i in range(m)if (a>>i)&1];howmany=0
  for l in range(1,m):
   if math.gcd(l,m)!=1:continue
   img=sum(1<<((i*l)%m)for i in T);p=gcd(img,f)
   if p not in B:
    # test inverse permutation, hence equality in both directions. The ideal proof
    # is also checked with the inverse polynomial membership test.
    v=pow(l,-1,m);inv=sum(1<<((j*v)%m)for j in range(m) if p&(1<<j));assert a.bit_length()==p.bit_length() and remainder(inv,a)==0
    howmany+=1;B[p]=(L,U)
   else:assert B[p]==(L,U)
  assert a in B;contributors.append((m,oct(a)[2:],L,U,howmany))
 return B

def split_from_other(h,m,t,B):
 f=(1<<m)+1;low=high=4096;dim=0
 # h has multiplicities t-e. Remove one of each non-empty factor as j decreases.
 for j in range(t-1,-1,-1):
  p=gcd(f,h) if h!=1 else 1
  if h!=1:h=polyquo(h,p)
  a=polyquo(f,p);q=1<<j.bit_count();u,v=B[a]
  low=min(low,u*q);high=min(high,v*q);dim+=p.bit_length()-1
  if h==1:break
 assert h==1;return low,high,dim

def main():
 assert __debug__
 archive=cache/'15m/cyclicCodeDatabase-2026-12-20.zip';z=zipfile.ZipFile(archive);mask=bytearray();anc=collections.defaultdict(list);B={};rows=collections.Counter();E=collections.Counter();traces=[];examples={};start=time.monotonic();cnt=0
 with z.open('cyclicCodeDatabase.txt')as fp:
  for i,s in enumerate(fp):
   prefix,pol=s.split(b'] poly=');n,k,w=prefix[1:].split(b', ');n=int(n);k=int(k);g=int(pol.split(b' ')[0],8);assert g.bit_length()==n-k+1 and g%2
   if not i%8:mask.append(0)
   if n%2:
    if n<=127:anc[n].append(g);lo,hi=bound(n,g)
    elif k<=10:lo=hi=weights(g,k)
    else:lo,hi=2,g.bit_count()
   else:
    h=polyquo(1+(1<<n),g);t=n&-n;m=n//t
    if m not in B:B[m]=classes(m,anc[m],traces)
    lo,hi,dim=split_from_other(h,m,t,B[m]);assert dim==k
    if k<=10:
     d=weights(g,k);assert lo<=d<=hi;lo=hi=d
   # Only now read the publication label.
   d=int(w);assert lo<=d<=hi;E[n,k,d]+=1
   if lo==hi:
    rows[n,k,d]+=1;mask[i//8]|=1<<(i%8);cnt+=1
    if (n,k,d)not in examples:examples[n,k,d]=(i+1,oct(g)[2:])
   if not (i+1)%1000000:print('row',i+1,'n',n,'confirmed',cnt,'seconds',round(time.monotonic()-start),flush=True)
 with open(data/'strict_database.csv',encoding='utf-8-sig',newline='')as f:
  hist={tuple(int(r[j])for j in ('n','k','d')):(int(r['total']),int(r['verified']))for r in csv.DictReader(f)}
 assert hist=={a:(v,rows[a])for a,v in E.items()}
 assert sum(v.bit_count()for v in mask)==cnt
 for name,col,things in [('strict_examples','n k d line octal',[a+examples[a]for a in sorted(examples)]),('odd_constituents','m octal L U orbit',traces)]:
  with open(data/(name+'.csv'),'w',encoding='utf-8-sig',newline='')as f:
   w=csv.writer(f,lineterminator='\n');w.writerow(col.split());w.writerows(things)
 (data/'strict_mask.bin').write_bytes(mask)
 audit={'mask_sha256':hashlib.sha256(mask).hexdigest(),'input_rows':i+1,'certified':cnt,'independent_histogram_nkd':len(rows),'odd_orbits_used':len(traces),'nkd_checked':len(hist),'other':i+1-cnt}
 print(audit,flush=True);(vd/'layer_2.json').write_text(json.dumps(audit,indent=2,sort_keys=True)+'\n')
if __name__=='__main__':main()
