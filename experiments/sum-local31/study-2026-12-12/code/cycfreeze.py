from xmake import replace as sub
import json
from pathlib import Path
from covergrid import setup
FROZEN=['prefixBare','prefixNull']
def build():
    s=Path("cycle.cpp").read_text()
    s=sub(s,'if(mode=="prefixFree"){ballot=1;style=1;}','''if(mode=="prefixFree"||mode=="prefixNull"){ballot=1;style=1;}
        if(mode=="prefixBare"){ballot=4;style=1;}''')
    s=sub(s,'mode!="pairnull"&&candidate','mode!="pairnull"&&mode!="prefixNull"&&candidate')
    Path("circulation.cpp").write_text(s)
    s=Path("cycleaudit.py").read_text()
    s=sub(s,'+PAIR+BAND+CYCLIC', '+PAIR+BAND+CYCLIC+'+repr(FROZEN))
    Path("circaudit.py").write_text(s)
    s=Path("cyclerun.py").read_text().replace('import cycleaudit','import circaudit')
    Path("circrun.py").write_text(s)
    s=Path("cycle.sh").read_text().replace("build/cycle-","build/circulation-").replace("cycle.cpp","circulation.cpp").replace("cycleaudit","circaudit").replace("cyclerun","circrun")
    Path("circ.sh").write_text(s)
    A=json.load(open("cyclehold.json"))
    m="sysStair sysPlain cycHist cycleonly cycRawHist prefixFree prefixBare prefixNull pair pairnull orbdual orbbasic adapt".split()
    setup("cyclehold",A,8.,3,m,901387418)
if __name__=="__main__":build()
