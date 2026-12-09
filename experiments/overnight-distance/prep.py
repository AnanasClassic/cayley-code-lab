import json,random,hashlib
from pathlib import Path
a=json.loads(Path('references.json').read_text())
meta={}
for r in a:
 name=r['id'];p=Path('inputs',name+'.txt')
 assert hashlib.sha256(p.read_bytes()).hexdigest()==r['H_sha256']
 meta[name]=[r['group'],r['reference'],r['exact']]
for i in range(20):
 name='fresh%02d'%i
 rng=random.Random(92026121000+i)
 h=['0'*j+'1'+'0'*(99-j)+format(rng.getrandbits(100),'0100b') for j in range(100)]
 Path('inputs',name+'.txt').write_text('\n'.join(h)+'\n')
 meta[name]=['Fresh',None,False]
for name in meta:
 h=Path('inputs',name+'.txt').read_text().splitlines()
 a=[f'{i+1} {j+1} 1' for i,s in enumerate(h) for j,v in enumerate(s) if v=='1']
 Path('inputs',name+'.mtx').write_text(f'%%MatrixMarket matrix coordinate integer general\n{len(h)} {len(h[0])} {len(a)}\n'+'\n'.join(a)+'\n')
Path('meta.json').write_text(json.dumps(meta))
