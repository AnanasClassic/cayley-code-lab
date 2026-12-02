import json
import sys
from inputs import get_input
from prepare import ROOT
case=json.loads((ROOT/'case.json').read_text())
split='followup' if '--followup' in sys.argv else 'native'
lo,hi=json.loads((ROOT/'protocol.json').read_text())[split]['seeds']
with (ROOT/('starts-'+split+'.txt')).open('w') as f:
    print(hi-lo+1,file=f)
    for seed in range(lo,hi+1):
        _,order,data=get_input(case,'permuted',seed)
        print(seed,*order,file=f)
        print(data,end='',file=f)
