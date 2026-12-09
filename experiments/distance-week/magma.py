"""Generate Magma input for a licensed installation. No benchmark results are imported."""
import json,sys
from pathlib import Path
for r in json.loads(Path('benchmarks.json').read_text()):
    if len(sys.argv)>1 and r['id'] not in sys.argv[1:]:continue
    h=Path('H',r['id']+'.txt').read_text().splitlines()
    print('H := Matrix(GF(2), %d, %d, [%s]);'%(len(h),r['n'],','.join(''.join(h))))
    print('C := Dual(LinearCode(H));')
    print('print "'+r['id']+'"; time MinimumWeight(C);')
