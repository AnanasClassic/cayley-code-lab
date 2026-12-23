"""Assemble the minimum dependencies of a matched single-core panel."""
from pubtool import Kit,root,paper,src
from pathlib import Path
import json,sys,hashlib,re
def helpers(k):
    k.defs('analysis','import numpy as np,csv\nfrom pathlib import Path\nT=Path("tables");T.mkdir(exist_ok=True)','write')
    k.defs('prepare','import hashlib,random','digest canonical random_data')
    k.defs('numstudy','from math import comb','d0')
    k.defs('mergepanel','import json\nfrom pathlib import Path','fresh')
    k.defs('coveraudit','from pathlib import Path','rank gen')
    k.defs('check','from pathlib import Path\nfrom functools import lru_cache\nimport hashlib\nMETA={}\n@lru_cache(None)','matrix verify parse')
    k.defs('stats','from check import META,verify','weight')
    k.defs('launch','from check import META,matrix,verify,parse\nfrom pathlib import Path\nimport hashlib,time,random,os,json\nQ=set()','clock digest save make')
    k.defs('panostats','import numpy as np,collections,json,gzip,statistics,math\nfrom pathlib import Path\nfrom prepare import digest,canonical\nfrom stats import META,weight,verify\nfrom analysis import write','load ci sign')
    k.defs('neighplan','from pathlib import Path\nfrom launch import make\nimport json','method')
    k.defs('blendplan','from neighplan import *','blend')
    k.defs('neightune','from math import comb','settings address check_counter')
    k.defs('blendtune','from neightune import check_counter','grades')
    k.add('onecore.py panels.py')
    # Only use the dynamic selectors that the corresponding benchmark injects.
    a=src('panorun','run')
    b=src('panorun','runall')
    a=a[:a.index('    if m in l.Q:')]+a[a.index('    directory='):]
    a=a[:a.index('    am=choose')]+'    am=m\n'+a[a.index('    binary='):]
    b=b[:b.index("    if Path('build/rw')")]+b[b.index('    host='):]
    b=b[:b.index('    if set(methods)&l.Q:')]+b[b.index("    if part=="):]
    b='\n'.join(line for line in b.splitlines() if "startswith('rw')"not in line)
    k.put('panorun.py','import launch as l\nimport os,json,time,socket,gzip,subprocess\nfrom pathlib import Path\n'+src('panorun','inputs')+a+b+'\n')
def panels(k,labels,frozen):
    for name in labels.split():
        k.add(f'{name}.json results/{name}/plan.json results/{name}/*.json.gz tables/{name}-*')
        for v in json.load(open(name+'.json')):k.add('inputs/'+v['id']+'.txt')
        for log in sorted(Path('logs').glob(name+'-*.out')):
            keep=[s for s in log.read_text().splitlines() if s.startswith(('Model name:','Thread(s) per core:','g++ (GCC)','#define __POPCNT__','#define __AVX512VPOPCNTDQ__','Architecture:'))or re.fullmatch('[a-f0-9]{64}  [^ /][^ ]*',s)]
            if keep:k.put(str(log.with_suffix('.build.txt')),'\n'.join(keep)+'\n')
    for s in frozen.split():
        path='docs/'+s+'.sha256';k.add(path)
        for line in Path(path).read_text().splitlines():
            digest,f=line.split('  ',1)
            k.add(f)
            assert hashlib.sha256(k.data[f]).hexdigest()==digest,f
def dry(k):
    import tempfile
    d=Path(tempfile.mkdtemp(dir='../tmp',prefix=k.name+'-test-'))
    for filename,z in k.data.items():
        p=d/filename;p.parent.mkdir(parents=True,exist_ok=True);p.write_bytes(z)
    (d/'SHA256SUMS').write_text(''.join(hashlib.sha256(z).hexdigest()+'  '+s+'\n'for s,z in sorted(k.data.items())))
    print(d)
def verify(k,prefix,programs,extra='',setup='',checks=''):
    k.put('verify.py',Path('panelverify.py').read_text()+'\n'+setup+'\n'+
          f"analysis({prefix!r},{programs!r},{extra!r})\n"+checks+'\nprint("PASS")\n')

