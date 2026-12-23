"""No database label is used: independently canonicalize multiplicity vectors of binary cyclic ideals.
Builds an unsigned-byte linear map to f-adic coordinates with Python, reads the archive once,
and calls the included C++17 counter. Does not read, infer or calculate distances.
"""
from shared import *
from validate_layer import gcd,polyquo,div
from functools import lru_cache
import subprocess,shutil,time,tempfile,io
from collections import Counter

@lru_cache(None)
def prepare(m):
 f=(1<<m)|1
 # F_2-irreducible factors are separated by the dyadic orbit sums of x^j mod f.
 # In an extension these sums are fixed by Frobenius, hence 0 or 1. Their number
 # equals the number of irreducibles. Pairwise disjoint supports make them independent.
 U=set();sums=[]
 for j in range(m):
  if j in U:continue
  q=0
  while j not in U:q|=1<<j;U.add(j);j=(2*j)%m
  sums.append(q)
 factors=[f]
 for q in sums:
  R=[]
  for p in factors:
   h=gcd(q,p)
   if h>1:R.append(h)
   if h!=p:R.append(polyquo(p,h))
  factors=R
 assert len(factors)==len(sums)and sum(a.bit_length()-1 for a in factors)==m
 F=sorted(factors);perms=set()
 for a in range(m):
  if math.gcd(a,m)!=1:continue
  pm=[]
  for p in F:
   if p==f:pm.append(0);continue
   y=sum(1<<((i*a)%m)for i in range(m)if (p>>i)&1);pm.append(F.index(gcd(y,f)))
  assert sorted(pm)==list(range(len(F)));perms.add(tuple(pm))
 return F,sorted(perms)

def header(n,count):
 t=n&-n;m=n//t;F,pm=prepare(m);p=[n,m,t,len(F),count]+[f.bit_length()-1 for f in F]+[len(pm)]+[j for x in pm for j in x];cols=[]
 for i in range(n):
  y=h=0
  for f in F:
   x=1<<i
   for _ in range(t):x,r=div(x,f);y|=r<<h;h+=f.bit_length()-1
  assert h==n;cols.append(y);p.extend((y>>(64*k))&((1<<64)-1)for k in range(5))
 assert len(rref(cols,n))==n
 return (' '.join(map(str,p))+'\n').encode()

def main():
 assert __debug__;start=time.monotonic();counts=Counter()
 for r in read(D/'strict_database.csv'):counts[int(r['n'])]+=int(r['total'])
 with tempfile.TemporaryDirectory()as tmp:
  src=Path(__file__).with_name('orbit_count.cpp');exe=Path(tmp)/'orbits';subprocess.run([shutil.which('c++'),'-O2','-std=c++17',str(src),'-o',str(exe)],check=True)
  with (Path(tmp)/'info').open('wb')as fout,subprocess.Popen([str(exe)],stdin=subprocess.PIPE,stdout=fout)as pr,zipfile.ZipFile(CACHE/'15m/cyclicCodeDatabase-2026-12-20.zip')as z,z.open('cyclicCodeDatabase.txt')as fp:
   for n in sorted(counts):
    p=pr.stdin;p.write(header(n,counts[n]));w=(n+7)//8;pending=bytearray()
    for i in range(counts[n]):
     line=next(fp);u,v=line.split(b'] poly=');q,k,_=u[1:].split(b', ');assert int(q)==n;g=int(v.split(b' ')[0],8);pending+=g.to_bytes(w,'little')+int(k).to_bytes(2,'little')
     if len(pending)>100000:p.write(pending);pending.clear()
    p.write(pending)
    if n%25==0 or counts[n]>200000:print('checked length',n,'rows',counts[n],'seconds',round(time.monotonic()-start),flush=True)
   assert not fp.read(1);p.close();assert pr.wait()==0
  result=(Path(tmp)/'info').read_text();rows=[tuple(map(int,s.split(',')))for s in result.splitlines()]
 cl={(int(r['n']),int(r['k'])):r for r in read(A/'class_counts.csv')if int(r['rows'])}
 assert {(n,k)for n,k,*_ in rows}==set(cl)and len(cl)==len(rows)
 output=[];allmatch=Counter()
 for n,k,tot,distinct,repeats in rows:
  c=cl[n,k];b=int(c['orbits_counted']);assert int(c['rows'])==tot and tot-distinct==repeats and distinct<=b
  output.append(dict(n=n,k=k,rows=tot,orbits_file=distinct,repeated=repeats,all_orbits=b,complete=int(b==distinct),release_threshold=c['threshold']));allmatch['nonempty']+=1;allmatch['rows']+=tot;allmatch['multipliers_distinct']+=distinct;allmatch['cells_complete']+=int(b==distinct);allmatch['cells_partial']+=int(b!=distinct);allmatch['rows_in_complete_cells']+=tot*int(b==distinct)
 put(A/'orbit_audit.csv',output);print(allmatch,flush=True);dump(V/'orbits.json',allmatch)
if __name__=='__main__':main()
