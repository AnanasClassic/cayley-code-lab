"""Development screen on a deliberate hard subset of xhold. No holdout claims."""
from covergrid import setup
from pathlib import Path
from edgegen import OPTIONS
import json
def run():
    H=json.loads(Path('xhold.json').read_bytes())
    ids={0,1,2,3,4,5,6,9}
    cases=[r for i,r in enumerate(H)if i//24 in ids and i%24>=15]
    methods=['steady','eqblend','eqzero','eqshallow','eqonly','eqforce']
    setup('edgedev',cases,7.,2,methods,200380823)
if __name__=='__main__':run()
