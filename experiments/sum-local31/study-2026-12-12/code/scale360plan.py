import csv,json,zipfile,random
from pathlib import Path as P
from web171plan import freeze
from prepare import digest
d=P('../../outputs/01a26aa1-a19a-7463-afc2-89b6839760a7/matrices-v1')
assert digest((d/'manifest.csv').read_bytes())=='ffbf9a6f39f7bacd9f98907d0fb23ae76cf70f13ae3a15ff42403712891dfe9e'
methods=json.load(open('results/sealed/plan.json'))['methods']
assert len(methods)==12
H=[];groups=[];seeds=[36122101,36122102,36122103];order=154103
r=random.Random(order)
with zipfile.ZipFile(d/'open.zip')as z:
 for row in csv.DictReader((d/'manifest.csv').open()):
  if row['panel']!='SCALE360':continue
  i=row['id'];data=z.read('SCALE360/'+i+'.txt');assert digest(data)==row['sha256']
  p=P('scaleH',i+'.txt');p.parent.mkdir(exist_ok=True)
  if not p.exists():p.write_bytes(data)
  assert p.read_bytes()==data
  H.append(dict(id=i,n=int(row['n']),k=int(row['k']),family=row['family'],sha256=row['sha256'],rref_sha256=row['rref_sha256']))
for seed in seeds:
 for h in r.sample(H,len(H)):groups.append([h['id'],seed,r.sample(list(methods),12)])
assert len(H)==360
print(freeze(P('scale360.json'),H),freeze(P('results/scale360/plan.json'),dict(groups=groups,methods=methods,seconds=120.,input='scaleH',seeds=seeds,shuffle=order)))
