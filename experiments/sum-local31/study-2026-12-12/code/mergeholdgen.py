from xmake import replace
from pathlib import Path
def main():
    s=Path('mergetest.cpp').read_text()
    s=replace(s,'#include "pairselect.hpp"','#include "pairhold.hpp"')
    s=replace(s,'    double wall0=now()', '''    if(a.mode>=100)cut=cost::choose_plan(r,a.t,a.mode-100,D);
    double wall0=now()''')
    s=replace(s,'cut=cost::choose_plan(r,a.t,a.mode,D);cost::invoke','if(a.mode<100)cut=cost::choose_plan(r,a.t,a.mode,D);\\n                cost::invoke'.replace('\\n','\n'))
    Path('mergehold.cpp').write_text(s)
    p=Path('pairselect.hpp').read_text()
    p=replace(p,'int m=r.m,c=r.c-int(r.even);','int m=r.m,c=r.c-int(r.even);\n    if(action==43)action=(t<=5)?30:32;')
    p=replace(p,'action!=40&&action!=41','action!=40&&action!=41&&action!=42')
    p=replace(p,'d.cuts=(action>=31&&action<=34)?','if(action==42)action=32;\n    d.cuts=(action>=31&&action<=34)?')
    Path('pairhold.hpp').write_text(p)
    run=Path('mergetest.py').read_text()
    run=replace(run,"BASE={'parity':30,'one':31,'vol':32,'three':33,'union':34,'incremental':35,'uniform':36,'priced':37,'auto':38}","""BASE={'parity':30,'one':31,'vol':32,'three':33,'uniform':36,'priced':37,'unifvol':42,'switch':43,
      'bare-one':131,'bare-vol':132,'bare-three':133,'bare-priced':137}""")
    run=replace(run,"'sweep-faces','sweep-path','sweep-fixed','path'","'sweep-faces','sweep-path','sweep-fixed'")
    run=replace(run,"if mode>=30:","if mode>=30:\n        mode%=100\n        if mode==43:mode=30 if t<=5 else 32")
    run=replace(run,'if not manual and mode not in(36,39,40,41):','if not manual and mode not in(36,39,40,41,42):')
    run=replace(run,'for mode in range(30,42):','for mode in BASE.values():')
    x=run.index("    if label=='mergedev':");y=run.index('    ctr=collections.Counter()',x)
    run=run[:x]+"""    from mergepanel import trial
    groups,cases,rng=trial(label)
    builds=['native','scalar']
"""+run[y:]
    Path('mergehold.py').write_text(run)
    s=Path('mergetest.sh').read_text().replace('mergetest','mergehold').replace('pairselect.hpp','pairhold.hpp')
    Path('mergehold.sh').write_text(s)
    s=Path('mergeaudit.py').read_text().replace('from mergetest import *','from mergehold import *')
    Path('mergehaudit.py').write_text(s)
    s=Path('mergestats.py').read_text().replace('from mergeaudit','from mergehaudit').replace('mergedev','mergehold')
    s=replace(s,"        if 'priced'in v:", """        for base in ('one','vol','three','priced'):
            for col in ('builds','probes','peak','encounters','matches','d','cuts','acts'):
                assert v[base][col]==v['bare-'+base][col]
        if 'priced'in v:""")
    s=replace(s,"'learned')","'learned','bare-vol','bare-priced','vol')")
    s=replace(s,"('auto','priced','fast','switch') and meth in ('union','three','parity','vol','sweep-path','auto','priced')","('vol','priced','bare-vol','bare-priced','switch')and meth in ('bare-one','bare-three','bare-vol','three','parity','vol','sweep-path','sweep-faces','priced')")
    Path('mergehstats.py').write_text(s)
if __name__=='__main__':main()
