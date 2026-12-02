from pathlib import Path
import json,hashlib
root=Path(__file__).resolve().parent
for name,sha in json.loads((root/'SHA256.json').read_text()).items():
    assert hashlib.sha256((root/name).read_bytes()).hexdigest()==sha,name
print('All retained files match their SHA-256 digests.')
