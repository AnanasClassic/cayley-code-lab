from pubtool import *
import json
k=Kit('k48')
k.add('qc/K48.txt exact-data/K48.json source/reference_word.json')
for fn in ('source/kasai.json','qc/extra.json'):
    k.put(fn,json.dumps([json.load(open(fn))[-1]],indent=1)+'\n')
k.add('results/k48/*.json results/kplus/*.json results/kbias/*.json results/kshift/*.json results/independent/K48-*.json results/qr34/*.json results/qr36/*.json results/qr34/checkpoints/*.ckpt results/qr36/checkpoints/*.ckpt results/proof30/*.json results/proof32/*.json')
k.add('tables/K48-*.csv tables/K48-qr.json tables/qr34-audit.json tables/qr36-audit.json tables/proof30-*.json tables/proof32-*.json')
k.add('qraudit.py qrpool.py independent.py witness.py cover.py proof.py branch.cpp pack.cpp wide.hpp wide.cpp')
k.defs('probe','import os','aff')
k.defs('make_exact','','lifted')
k.defs('exact_run','from pathlib import Path\nimport hashlib','digest')
k.defs('prepare','import hashlib','canonical digest')
k.put('verify.py',Path('panelverify.py').read_text().split('def setup(')[0]+Path("k48verify.inc").read_text())
k.put('README.md',Path("k48-readme.md").read_bytes())
k.cpplibs('bias.cpp pivotal.cpp')
k.save()
