"""Balanced, previously unmeasured 16-family exact trial."""
import panels as p, json
from covergrid import setup
from xmake import OPTIONS
from pathlib import Path
def shape(i):
    n=[94,109,123,137][i//6]+[0,3,5,7,10,12][i%6]
    rate=[.36,.425,.48,.54,.605,.675][(i%6+i//6)%6]
    return n,round(n*rate)
def run():
    groups=p.families+['mixed-rows','swaps','qc-sparse']
    trials=p.build('xhold',716264804,groups,24,shape)
    prev=set()
    for path in Path('.').glob('*.json'):
        if path.stem=='xhold':continue
        vals=json.loads(path.read_bytes())
        if type(vals)!=list:continue
        for v in vals:
            if isinstance(v,dict):prev.add(v.get('rref',v.get('rref_sha256')))
    for v in trials:
        assert v['rref']not in prev,(v['id'],v['rref'])
        prev.add(v['rref'])
    methods=['steady','combined','bz','pbstar','A-full-5-3-10']+OPTIONS
    setup('xhold',trials,6,3,methods,582134819)
if __name__=='__main__':run()
