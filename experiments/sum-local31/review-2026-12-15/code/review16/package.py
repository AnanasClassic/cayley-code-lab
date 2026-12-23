from pathlib import Path
from hashlib import sha256
from zipfile import ZipFile, ZIP_DEFLATED
from pypdf import PdfReader
import json,shutil,subprocess,sys
outdir=Path('../../outputs')
pdf='linear-theory-review.pdf'
zipname='linear-theory-review.zip'
source=Path('output/pdf')/pdf
data={f:Path(f).read_bytes() for f in ['math.tex','build.py','verify.py','tests.json','four.py','four.json','make.sh','README.md']}
data[pdf]=source.read_bytes()
for root in ('snapshot','resumed','code'):
 for f in sorted(Path(root).rglob('*')):
  if f.is_file() and not f.name.startswith('.') and f.suffix != '.pyc':
   data[str(f)]=f.read_bytes()
assert len([f for f in data if f.startswith('snapshot/')])==12
assert len([f for f in data if f.startswith('resumed/')])==8
hashes=''.join(sha256(c).hexdigest()+'  '+n+'\n' for n,c in sorted(data.items()))
data['SHA256SUMS.txt']=hashes.encode()
with ZipFile(outdir/zipname,'w',compression=ZIP_DEFLATED) as z:
 for name,content in data.items():z.writestr(name,content)
with ZipFile(outdir/zipname) as z:
 assert z.testzip()==None
 for name,content in data.items():assert z.read(name)==content
 for item in z.read('snapshot/SHA256SUMS.txt').decode().splitlines():
  digest,f=item.split('  ')
  assert sha256(z.read('snapshot/'+f)).hexdigest()==digest
 z.extractall('tmp/final-check')
shutil.copyfile(source,outdir/pdf)
doc=PdfReader(outdir/pdf)
assert len(doc.pages)==len(doc.outline)==7
print('Pages',len(doc.pages),'ZIP files',len(data))
print(doc.pages[0]['/Annots'][0].get_object()['/A']['/URI'])
print('hash',sha256((outdir/pdf).read_bytes()).hexdigest())
assert (outdir/pdf).read_bytes()==(Path('tmp/final-check')/pdf).read_bytes()
for i,page in enumerate(doc.pages,1):
    text=page.extract_text()
    assert f'{i}   /   7' in text and len(text)>2200 and '\ufffd' not in text
print('PDF page labels and content checked')
