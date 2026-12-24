"""Lossless packing of one generated JSON log per repetition, in frozen plan order."""
import json,gzip,sys,hashlib
from pathlib import Path
def expected(root):
    plan=json.loads((root/'plan.json').read_bytes())
    for name,i,order in plan['groups']:
        for m in order:
            path=root/f'{name}_{i}_{m}.json'
            assert path.parent==root
            yield path,(name,i,m)
def compress(label):
    root=Path('results',label);stream=root/'events.jsonl.gz'
    n=0
    if not stream.exists():
        p=stream.with_suffix('.tmp')
        with p.open('xb')as handle,gzip.GzipFile(fileobj=handle,mode='wb',mtime=0,compresslevel=7)as out:
            for path,key in expected(root):
                raw=path.read_bytes()
                assert raw.endswith(b'\n')and raw.count(b'\n')==1
                event=json.loads(raw)
                assert (event['name'],event['seed'],event['method'])==key
                out.write(raw)
        p.rename(stream)
    with gzip.open(stream,'rb')as source:
        for path,key in expected(root):
            raw=next(source)
            if path.exists():assert raw==path.read_bytes()
            event=json.loads(raw)
            assert (event['name'],event['seed'],event['method'])==key
            n+=1
        assert next(source,None) is None
    print(label,n,stream.stat().st_size,hashlib.sha256(stream.read_bytes()).hexdigest(),flush=True)
def restore(label):
    root=Path('results',label);stream=root/'events.jsonl.gz'
    if not stream.is_file():return
    with gzip.open(stream,'rb')as source:
        for path,key in expected(root):
            raw=next(source);event=json.loads(raw)
            assert (event['name'],event['seed'],event['method'])==key
            if path.exists():assert path.read_bytes()==raw
            else:path.write_bytes(raw)
        assert next(source,None) is None
if __name__=='__main__':
    for label in sys.argv[2:]:
        assert sys.argv[1]in ('compress','restore')
        globals()[sys.argv[1]](label)
