from launch import make
from pathlib import Path
import json
def mode(t,v,mix,table):
    grids=["3-1-6-3-18-1-1-100-50-4","3-0-5-5-19-1-1-100-50-4",
           "3-1-6-3-19-1-1-135-58-4","3-0-4-4-19-1-1-100-50-4"]
    return f"w-{t}-{v}-"+grids[table]+f"@{mix}"
def arms():
    a={}
    for c in range(4):
        for j in (128,2048):
            for m,(t,v) in dict(opt=(8,0),cal=(16,0),uniform=(9,0),original=(10,0),
                            sorted=(11,0),proportional=(12,0),universal=(15,0),guarded=(18,10),
                            hard=(2,100),biased=(7,700),representative=(1,0)).items():
                a[f'{m}-{c}-{j}']=mode(t,v,j,c)
    return a
if __name__=='__main__':
    d=json.load(open('allocdev.json'))
    assert len(d)==108
    make('allocdev',[x['id']for x in d],[48500325,48500326],list(arms().values()),.67,86334194)
