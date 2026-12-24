"""Read the academic alist sources specified in the input manifest. No third-party code."""
from pathlib import Path
import json,re,subprocess
from concurrent.futures import ThreadPoolExecutor
files=json.loads(Path('source/external-urls.json').read_text())
dest=Path("source/alists")
dest.mkdir(exist_ok=True)
def get(item):
    url,name=item
    assert re.fullmatch(r"https://(www\.inference\.org\.uk/mackay/codes/|rptu\.de/fileadmin/chaco/public/alists_)[a-zA-Z0-9._/-]+",url) and '..' not in url
    assert re.fullmatch(r'[MR]_[a-zA-Z0-9._-]+',name)
    out=dest/name
    if out.exists():return
    p=subprocess.run(['curl','-fsSL','--proto','=https','--connect-timeout','12','--max-time','45','--retry','1','--max-filesize','1000000',url],capture_output=True)
    if p.returncode or not p.stdout or b'<html' in p.stdout[:400].lower():
        print('FAILED',name,p.returncode,p.stderr[:100],flush=True);return
    out.write_bytes(p.stdout)
with ThreadPoolExecutor(3) as pool:list(pool.map(get,files.items()))
print('files available',sum((dest/f).is_file()for f in files.values()),'of',len(files))

