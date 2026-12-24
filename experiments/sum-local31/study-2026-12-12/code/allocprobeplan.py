from launch import make
from pathlib import Path
import json
def arms():
    return dict(opt='8-0',uniform='9-0',original='10-0',sorted='11-0',proportional='12-0',universal='15-0',cal='16-0',guarded='18-10')
if __name__=="__main__":
    f=Path("allocprobe.json");q=Path('allochold.json').read_bytes()
    if f.exists():assert q==f.read_bytes()
    else:f.write_bytes(q)
    d=json.loads(q);assert len(d)==432
    make('allocprobe',[x['id']for x in d],[57618121,57618122,57618123],list(arms().values()),0.,3818643,256)
