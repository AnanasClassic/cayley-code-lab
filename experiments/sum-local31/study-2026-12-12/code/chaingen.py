"""Ferrers schedule generator. Shares all token and equality logic with cutmeet."""
from pathlib import Path
import cutgen
def make():
    s=cutgen.make()
    def sub(a,b):
        nonlocal s
        assert s.count(a)==1,a
        s=s.replace(a,b)
    sub('template<int R>struct Core{',Path('chainprice.inc').read_text()+'\ntemplate<int R>struct Core{')
    sub('    int uses[3]{};',Path('chainflow.inc').read_text()+'\n    int uses[3]{};')
    sub('kind>=0&&kind<=4','kind>=0&&kind<=19')
    sub('cap=(1ull<<power)','engine=kind/5;kind%=5;\n        cap=(1ull<<power)')
    sub('uses[best.kind]++;','how.push_back(best.kind);uses[best.kind]++;')
    sub('plan();\n        double planning','plan();\n        if(engine)chains();\n        double planning')
    sub('for(auto&u:tasks){','if(engine){for(auto&task:peel){process(task);if(stop)break;}}\n        else for(auto&u:tasks){')
    return s
if __name__=='__main__':Path('chainmeet.cpp').write_text(make())
def wrapper():
    s=Path("cutsolve.py").read_text()
    s=s.replace("MODES=['bits','pairs','whole','hybrid','balance']","SHAPES=['bits','pairs','whole','hybrid','balance']\nMODES=[k+m for k in ('','sorted-','peel-','yield-')for m in SHAPES]")
    return s.replace("./cutmeet","./chainmeet").replace("method='bits'","method='peel-hybrid'").replace("default='bits'","default='peel-hybrid'")
if __name__=='__main__':Path('chainsolve.py').write_text(wrapper())
