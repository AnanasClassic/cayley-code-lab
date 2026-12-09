"""Merge new runner outputs into an unpacked snapshot. Verify before replacing JSON."""
from pathlib import Path
import json,subprocess,sys
root=Path(__file__).resolve().parent
dest=root/'benchmarks.json'
records=json.loads(dest.read_text())
index={r['id']:r for r in records}
for path in sorted((root/'rows').glob('*/*.json')):
    result=json.loads(path.read_text())
    name=result.pop('id')
    method=result.pop('method')
    if path.stem!=name or path.parent.name!=method:raise ValueError(path)
    index[name]['local'][method]=result
candidate=root/'benchmarks.next.json'
candidate.write_text(json.dumps(records,separators=(',',':'))+'\n')
subprocess.run([sys.executable,str(root/'verify.py'),str(candidate)],check=True)
candidate.replace(dest)
