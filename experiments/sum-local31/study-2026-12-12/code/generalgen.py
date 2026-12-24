from xmake import replace as sub
from pathlib import Path
def base():
    s=Path("rebuild.cpp").read_text()
    s=sub(s,'            v->restrict_to(part,h);','''            // The common parent carries sums over previously processed parts.
            // Each isolated child starts its own work ledger at zero.
            v->bases=v->swaps=v->checks=v->inserts=v->queries=v->quick=v->seen=0;
            v->count1=v->count2=v->count4=0;
            v->restrict_to(part,h);''')
    return s
if __name__=="__main__":
    Path("general.cpp").write_text(base())
    Path("generalrun.py").write_text(Path("rebuildrun.py").read_text().replace("rebuild","general"))
    t=Path("rebuild.sh").read_text().replace("rebuild","general")
    t=sub(t,"suiteplan.py", "suiteplan.py diversemake.py")
    t=sub(t,'g++ --version|head -1','''srun --kill-on-bad-exit=1 --cpu-bind=threads "$py" -u diversemake.py "$1"
g++ --version|head -1''')
    Path("general.sh").write_text(t)
