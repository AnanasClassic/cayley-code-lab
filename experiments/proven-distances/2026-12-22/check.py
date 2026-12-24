import csv,glob,json,zipfile,itertools,collections
z=zipfile.ZipFile(glob.glob('Материалы/*08*/Результаты/matrices.zip')[0]);m=json.loads(z.read('manifest.json'));pool=[]
with open('catalog.csv','w',encoding='utf-8-sig') as f:
 w=csv.writer(f);w.writerow(['id','n','k','d_exact_reported','upper_only','basis','source'])
 for x in m:
  i,n,k,d=[x[a] for a in ('id','n','k','d_reference')]; b=i.startswith('BZ');ok=b or x['reported_magma_completed'];w.writerow([i,n,k,d if ok else '', '' if ok else d,'Hernando' if b else 'Magma completed' if ok else 'word only',x['source']]);
  if ok:pool.append((i,n,k,d))
a=list(csv.DictReader(open(glob.glob('Материалы/*16*/outputs/Linear-by*')[0])));t=collections.Counter((x['panel'],int(x['n']),int(x['k'])) for x in a)
p=collections.defaultdict(list)
for (i,n,k,d),(j,N,K,D) in itertools.combinations_with_replacement(pool,2):p[n*N,k*K].append((d*D,i,j))
with open('coverage.csv','w',encoding='utf-8-sig') as f:
 w=csv.writer(f);w.writerow(['panel','n','k','rows','matching_pairs','largest_product_d','factor1','factor2']);
 for panel,n,k in sorted(t):
  v=p[n,k];w.writerow([panel,n,k,t[panel,n,k],len(v),*max(v,default=('','',''))])
for panel in sorted(set(i[0] for i in t)):
 v=[(n,k) for a,n,k in t if a==panel];print(panel,len(v),sum(bool(p[x]) for x in v),sum(t[(panel,)+x] for x in v if p[x]),[(x,max(p[x])) for x in v if p[x]][:3])
print(len(pool),max(p));print([x for x in pool if x[1]==155]);print([x for x in z.namelist() if 'PK_31' in x])
def independent(rows):
 piv={}
 for r in rows:
  x=r
  while x and x.bit_length() in piv:x^=piv[x.bit_length()]
  if x:piv[x.bit_length()]=x;yield r
B=list(independent(sum(1<<j for j in range(32) if j&mask==v) for mask in range(32) if bin(mask).count('1')==2 for v in range(32) if v&mask==v));assert len(B)==16 and all(bin(x&y).count('1')%2==0 for x in B for y in B)
def expand(x):return sum(1<<(32*i) for i in range(32) if x>>i&1)
G=[expand(x)*y for x in B for y in B];H=list(independent([x<<(32*j) for j in range(32) for x in B]+[expand(x)<<j for j in range(32) for x in B]));
with zipfile.ZipFile('codes.zip','w',zipfile.ZIP_DEFLATED) as out:
 for name,rows in [('G',G),('H',H)]:out.writestr('RM32x32/'+name+'.txt',''.join(format(x,'01024b')+'\n' for x in rows))
 T=[[i for i,c in enumerate(s) if c=='1'] for s in z.read('PK_31/H_sparse.txt').decode().splitlines()];assert len(T)==93 and all(len(r)==5 for r in T)
 out.writestr('Tanner155x155/H_indices.txt',''.join(' '.join(str(i*155+j+1) for j in r)+'\n' for i in range(155) for r in T)+''.join(' '.join(str(j*155+i+1) for j in r)+'\n' for i in range(155) for r in T))
 out.writestr('README.txt','RM32x32: [1024,256,64], G and H: one binary row per line. RM(2,5) is self-dual [32,16,8].\nTanner155x155: [24025,4096,400] based on PK_31 [155,64,20] as reported by Webster. H_indices: each line lists 1-based positions of ones in a check. Redundant rows retained.\nProduct distance: any nonzero row has at least d2 nonzero entries, each in a column of weight at least d1. Outer product of minimum words attains d1*d2.\n')
 for name in ['catalog.csv','coverage.csv','check.py']:out.write(name)
 out.writestr('Webster-LICENSE.txt',z.read('Webster-LICENSE.txt'))
with zipfile.ZipFile('codes.zip') as f:
 assert not f.testzip();g,h=([int(s,2) for s in f.read('RM32x32/'+i+'.txt').splitlines()] for i in ['G','H']);assert len(list(independent(g)))==256 and len(list(independent(h)))==768 and all(bin(x&y).count('1')%2==0 for x in g for y in h);print(set(bin(x).count('1') for x in h));r=[list(map(int,l.split())) for l in f.read('Tanner155x155/H_indices.txt').splitlines()];assert len(r)==28830 and all(len(set(l))==5 for l in r) and collections.Counter(itertools.chain.from_iterable(r))==collections.Counter({i:6 for i in range(1,24026)});print(len(t),sum(t.values()))
