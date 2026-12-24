from launch import make
from pathlib import Path
import json
def arms():
    return dict(raw='20-0',uniform='21-0',random='22-0',limit='23-0',greedy='24-0',early='25-20',middle='25-52',late='25-92',linear='26-25',fraction='27-0',indiv='28-0')
if __name__=="__main__":
    f=Path("pointprobe.json");q=Path('pointhold.json').read_bytes()
    if f.exists():assert q==f.read_bytes()
    else:f.write_bytes(q)
    d=json.loads(q);assert len(d)==384
    make('pointprobe',[x['id']for x in d],[33693187,33693188,33693189],list(arms().values()),0.,3818644,256)
