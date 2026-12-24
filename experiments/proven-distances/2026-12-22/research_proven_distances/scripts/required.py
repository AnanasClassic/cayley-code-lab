"""Build the exact list of remote inputs for the numerical rerun. --download reads only pinned public documents and verifies SHA-256."""
from shared import *
import sys,subprocess
URL={}
for sub,record,files in [('','24792742','grasslTable.txt construct.g construct.mag construct.log cyclicCodeDatabase.txt'),('114/','25472920','grasslTable.txt construct.g construct.mag cyclicSearch-114.zip runs-2026-12-20.zip'),('15m/','25473074','README.md SHA256SUMS.txt coverage.txt cyclicCodeDatabase-2026-12-20.zip')]:
 for k in files.split():URL[sub+k]=f'https://zenodo.org/api/records/{record}/files/{k}/content'
root='https://raw.githubusercontent.com/m-webster/codeDistancePYPI/a4afe9c09bbf5790da9ecc05b65c5b62343979ad/'
URL.update({k:root+path for k,path in {'web1.xlsx':'paper%20results/01%20codeTables_GF2.xlsx','web2.xlsx':'paper%20results/02%20lifted_product_GF2.xlsx','websample':'examples/codeTables/GF2_sample.txt','weblp':'examples/lifted_product.py','websample32':'examples/codeTables/GF2_32.txt','websample64':'examples/codeTables/GF2_64.txt'}.items()})
URL.update(acm994='https://calgo.acm.org/994.zip');URL['acm994.zip']=URL.pop('acm994');URL['cc']='https://calgo.acm.org/1033.zip';URL['guava_codes2.g']='https://raw.githubusercontent.com/gap-packages/guava/a7e0ea291e5092d5f03cef0adb3eefa47dba72b2/tbl/codes2.g';URL['rpt_tanner']='https://rptu.de/fileadmin/chaco/public/alists_misc/Tanner_155_64.alist';URL['rpt_mackay']='https://rptu.de/fileadmin/chaco/public/alists_misc/MacKay_204.33.484.alist';URL['mac204']='https://www.inference.org.uk/mackay/codes/EN/C/204.33.484'
def main():
 if not __debug__:sys.exit("Disable -O")
 p=D/'required_sources.csv'
 if '--freeze'in sys.argv:
  put(p,(dict(key=name,bytes=(CACHE/name).stat().st_size,sha256=digest(CACHE/name),url=u) for name,u in URL.items()))
 snap=json.loads((D/'provenance.json').read_text()); assert digest(p)==snap['numerical_downloads']['sha256']
 ex=snap['additional_html_for_rptu_tables'];URL[ex['cache_file']]='https://rptu.de/channel-codes/ml-simulation-results'
 assert ex['cache_file']=='mac_rpt' and len(URL)==27
 for r in read(p)+[dict(key='mac_rpt',url=ex['url'],sha256=ex['sha256'])]:
  a=CACHE/r['key'];assert URL[r['key']]==r['url']
  if '--download'in sys.argv and not a.exists():
   a.parent.mkdir(parents=True,exist_ok=True);tmp=a.with_name(a.name+'.part');subprocess.run(['curl','-fsSL','--max-time','1200','--retry','1','-o',str(tmp),r['url']],check=True);assert digest(tmp)==r['sha256'];tmp.replace(a)
  assert digest(a)==r['sha256'],r['key']
 print('verified',len(URL))
if __name__=='__main__':main()
