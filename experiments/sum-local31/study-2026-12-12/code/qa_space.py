"""Reclaim only exact duplicates of generated input and output in prior QA extractions."""
from pathlib import Path
import sys,stat,filecmp
study=Path(__file__).resolve().parent
tmp=study.parent/'tmp'
targets=["release-risk-V614ws8t/risk","release-weighted-PUD0guxI/weighted",
         "weighted-test-7avw1bzn","weighted-test-ss_q40db",
         "release-windows-HGNYi9L2/windows","release-windows-wedbGHnj/windows",
         "release-k48-C8Wpoc28/k48","release-k48-rH8jzOJj/k48"]
assert study.name=='study' and tmp.is_dir() and tmp.resolve()==tmp and __debug__
def main():
    clean=sys.argv[1:]==['--copies']
    for name in targets:
        root=tmp/name;assert root.resolve()==root and (root/'SHA256SUMS').is_file(),root
        count=total=other=0
        for part in ('inputs','tables','results'):
            for path in (root/part).rglob('*'):
                if not stat.S_ISREG(path.lstat().st_mode):continue
                q=study/path.relative_to(root)
                assert path.resolve()==path and path.is_relative_to(tmp)
                if (q.is_file()and q.resolve()==q and not path.samefile(q)
                    and path.suffix in ('.txt','.json','.gz','.csv','.tsv','.mtx')
                    and path.read_bytes()==q.read_bytes()):
                    count+=1;total+=path.stat().st_size
                    if clean:path.unlink()
                else:other+=1
        print(name,count,round(total/2**20,2),'MiB','other',other,flush=True)
if __name__=="__main__":main()
