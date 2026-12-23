"""Read the 10 printed tables (not figures or simulation files) on the RPTU reference page.
No code distances are inferred. Rows about symbol codes are explicitly outside the binary comparison.
"""
from shared import *
from bs4 import BeautifulSoup as BS
from urllib.parse import urljoin
import sys
P=next(r for r in read(ROOT/'literature/sources.csv')if r['id']=='RPTU');path=CACHE/'mac_rpt'
if not path.exists() and '--download'in sys.argv:
 import subprocess
 path.parent.mkdir(parents=True,exist_ok=True);p=path.with_suffix('.tmp');subprocess.run(['curl','-fsSL','--max-time','90','-o',str(p),P['url']],check=True);assert digest(p)==P['sha256'];p.rename(path)
assert digest(path)==P['sha256']
tables=BS(path.read_bytes(),'html.parser').find_all('table');assert len(tables)==10
T=[]; R=read(D/'evidence_status.csv');pairs={(r['n'],r['k'])for r in R};review={(r['n'],r['k'])for r in read(A/'decisive_groups.csv')if r['scope']=='longest'and r['method_1']=='Linear'and r['method_2']=='SUM'}
for j,t in enumerate(tables):
 c=['5G_NR','LDPC','NB_LDPC','Array','Turbo','BCH','RS','Polar','Reed_Muller','Other'][j];rows=t.find_all('tr');h=[x.get_text(strip=True).lower().replace(' ','')for x in rows[0].find_all(['th','td'])];p='dmin'if 'dmin'in h else 't' if 't'in h else ''
 for l,r in enumerate(rows[1:],1):
  e=r.find_all('td');x=[' '.join(b.stripped_strings)for b in e];assert len(x)==len(h);n,k=x[1:3];assert 0<int(k)<=int(n);d=x[h.index(p)]if p else '';assert not d or d.isdigit();link=e[-1].find('a',href=True);b=j not in (2,6)
  T.append(dict(block=c,index_in_block=l,name=x[0],N=n,K=k,units='binary'if b else'nonbinary_with_bit_counts'if j==2 else'symbols',column=p,value=d,link=urljoin(P['url'],link['href'])if link else'',target_pair=int((n,k)in pairs)if b else'',decisive_pair=int((n,k)in review)if b else''))
assert {r['name']:r['value']for r in T if ('Tanner' in r['name']or'204.33'in r['name'])}=={'Tanner (3,5)':'20','MacKay 204.33.484':'8'}
path=Path(sys.argv[sys.argv.index('--out')+1])if '--out'in sys.argv else D;put(path/'rptu_tables.csv',T)
b=[r for r in T if r['units']=='binary'];p=[r for r in b if r['column']=='dmin'and r['value']];print(len(T),len(b),len(p),len({(r['N'],r['K'])for r in b}),len({(r['N'],r['K'])for r in p}));print([r['name']+' '+r['N']+' '+r['K']for r in b if r['target_pair']]);assert not any(r['decisive_pair']for r in b)
