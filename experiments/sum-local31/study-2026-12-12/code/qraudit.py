"""Verify the stored classical QEDist-RS exclusions and parity reduction."""
from pathlib import Path
import json,csv,sys
from qrpool import case,verify,atomic
from exact_run import digest
from independent import completed
def study(cutoff):
    assert cutoff in (30,32,34,36)
    path,meta=case()
    bset=set();records=[]
    for w in range(26,cutoff+1,2):
        if w<=32:
            v=json.loads(Path(f'results/independent/K48-{w}.json').read_text())
            a=v['result']
            assert v['returncode']==0 and v['input']==digest(path) and v['h']==meta['sha256']
            assert a['protocol']=='w30-auto' and a['effective_cutoff']==w and a['symmetry']
            assert a['matrix_sha256']=="2b863c7db217f23460fa8791571547ef9dcddf2205ee385947eba61574914e42"
            nt=int(v['cmd'][6]);assert len(v['cpu'])==nt
            completed(a,w,nt,meta);bset.add(v['binary'])
            row=dict(label='independent',w=w,lower=w+2,shards=1,tasks=a['total_frontier_tasks'],nodes_unique=a['nodes'],nodes_including_repeated_setup=a['nodes'],jobs=[v['job']],binaries=[v['binary']],threads=[nt],worker_s=v['wall']*nt,max_wall=v['wall'],h=v['h'],input=v['input'])
        else:
            tag='qr'+str(w);verify(tag,w,1 if w==34 else 192)
            row=json.loads(Path('tables',tag+'-audit.json').read_text())
            bset.update(row['binaries'])
        records.append(row)
        print(w,row['tasks'],row['nodes_unique'],round(row['worker_s'],2),'d >=',w+2)
    assert len(bset)==1
    atomic(Path('tables/K48-qr.json'),records)
if __name__=="__main__":study(int(sys.argv[1]))
