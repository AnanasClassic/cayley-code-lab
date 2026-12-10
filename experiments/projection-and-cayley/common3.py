import os,json,time,random,hashlib,traceback
from pathlib import Path
from functools import lru_cache

ROOT=Path(__file__).resolve().parent
os.chdir(ROOT)
OUT=Path(os.environ.get('OUT','results'))
OUT.mkdir(exist_ok=True,parents=True)
META=json.loads(Path('meta.json').read_text())
def save(path,data):
    path.parent.mkdir(parents=True,exist_ok=True)
    tmp=path.with_suffix('.tmp')
    tmp.write_text(json.dumps(data,sort_keys=True))
    tmp.replace(path)

def key(task):
    return hashlib.sha256(json.dumps(task).encode()).hexdigest()[:20]

@lru_cache(None)
def matrix(name):
    lines=Path('inputs',name+'.txt').read_text().splitlines()
    return len(lines[0]),[int(row[::-1],2) for row in lines]

def verify(name,ix):
    n,rows=matrix(name)
    if not ix or len(set(ix))!=len(ix) or min(ix)<1 or max(ix)>n:raise ValueError('bad support')
    word=sum(1<<(i-1) for i in ix)
    if any(bin(row&word).count('1')%2 for row in rows):raise ValueError('bad syndrome')
    if name in META and META[name][2] and len(ix)<META[name][1]:raise ValueError('below exact reference')
    return len(ix)

def retry(fn,task):
    for attempt in range(2):
        try:
            fn(task)
            return True
        except Exception:
            print(task,traceback.format_exc(),flush=True)
    return False
