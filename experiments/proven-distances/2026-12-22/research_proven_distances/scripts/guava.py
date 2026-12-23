"""Read the static GAP table and replay the PUBLISHED sample selection, not the GUAVA calculation."""
from shared import *
from database import grassl,pat
from collections import Counter
def go():
 s=(CACHE/'guava_codes2.g').read_text();g=[]
 for z in s.split('if YouWantThisCode(')[1:]:
  n,k,d,key=re.match(r'\s*(\d+),\s*(\d+),\s*(\d+),\s*"([^"]*)"',z).groups();tp=re.search(r'GUAVA_TEMP_VAR\s*:=\s*([^,;\s]+)',z).group(1).lstrip('[');g.append(dict(n=int(n),k=int(k),listed=int(d),ref=key,constructor=tp,has_recipe=int(tp!='false')))
 put(D/'guava_static.csv',g);G=grassl();put(D/'grassl_snapshot.csv',(dict(n=p[0],k=p[1],L=w[0],U=w[1])for p,w in sorted(G.items())))
 out=dict(guava_refs=len(set(m['ref']for m in g)),guava_lines=len(g),guava_nk=len({(m['n'],m['k'])for m in g}),guava_types=Counter(r['constructor']for r in g),snapshot=len(G),matching_bounds=sum(i==j for i,j in G.values()),snapshot_frame=len(set(G)&{(int(h['n']),int(h['k']))for h in read(D/'evidence_status.csv')}))
 with zipfile.ZipFile(CACHE/'15m/cyclicCodeDatabase-2026-12-20.zip')as db,db.open('cyclicCodeDatabase.txt')as f:
  rows=[]
  for i,t in enumerate(f):
   n=int(t[1:t.index(b',')]);
   if n>127:break
   if n>=7 and n%2==1:rows.append((i,t.rstrip()))
 # Sorted order asserted separately in the full audit; verify count below.
 out['universe_odd_7_127']=len(rows);sample=random.Random(20261220).sample(rows,2000);mask=(D/'strict_mask.bin').read_bytes();log=[]
 with zipfile.ZipFile(CACHE/'114/cyclicSearch-114.zip')as z:
  p=next(y[:-7]for y in z.namelist()if y.endswith('/sample/md0.out'))
  for c in range(4):
   v=z.read(p+f'sample{c}.txt').splitlines();a=z.read(p+f'md{c}.out').splitlines();assert len(v)==500 and len(a)==501 and a[-1]==b'done'
   for pos,(j,t)in enumerate(sample[c::4]):
    n,k,d,g,_=pat.fullmatch(t).groups();assert t==v[pos];h=re.fullmatch(rb'\[(\d+), (\d+), (\d+)\] gap=(\d+) true ms=(\d+)',a[pos]);assert h and h.groups()[:4]==(n,k,d,d) or a[pos]==b'['+b', '.join((n,k,d))+b'] TIMEOUT 300s'
    log.append(dict(block=c,index_in_block=pos+1,line=j+1,n=int(n),k=int(k),d=int(d),octal=g.decode(),guava_report=int(h[4]) if h else '',timeout=int(not h),verified_in_strict_mask=(mask[j//8]>>(j%8))&1))
 assert len({l['line']for l in log})==2000
 put(D/'guava_logs.csv',log);out.update(timeouts=sum(x['timeout']for x in log),strict_timeouts=sum(x['timeout']*x['verified_in_strict_mask']for x in log),sample_size=len(log),strict_sample=sum(t['verified_in_strict_mask']for t in log),sample_nk=len({(l['n'],l['k'])for l in log}))
 dump(V/'guava.json',out);print(out)
if __name__=='__main__':go()
