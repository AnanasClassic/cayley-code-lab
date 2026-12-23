"""Fork the frozen cyclic solver without changing any past experiments."""
from pathlib import Path
import re
from xmake import replace as sub
modes="overHist overPrefix overGate overFull pairGate pairFull prefixGate prefixFull cycGate cycFull".split()
weaves="overlap overlapall overlapraw bandall concert overHist overPrefix overGate overFull".split()
FILES="projected.hpp sweep.hpp mergecost.hpp pairselect.hpp bands.hpp cyclic-histo.hpp cycleplan.hpp roofprice.hpp roofframe.hpp".split()
def headers():
    dest=Path('gate');dest.mkdir(exist_ok=True)
    for f in FILES:
        s=Path(f).read_text()
        s=re.sub(r'#include "([^"]+)"',lambda m:m[0] if m[1]in FILES else '#include "../'+m[1]+'"',s)
        if f=="projected.hpp":
            s=sub(s,'uint32_t mask=0,shift=0;','uint32_t mask=0,shift=0,rhs=0;\n    int width=0;')
            s=sub(s,'M=1<<(u.c-int(u.even));','width=u.c-int(u.even);M=1<<width;')
            s=sub(s,'int widthbits=u.c-int(u.even),bits=widthbits;', 'int widthbits=this->width,bits=widthbits;')
            s=sub(s,'auto query=[&](U id,V<D> a){\n            uint32_t slot=a.key&mask;', 'auto query=[&](U id,V<D> a){\n            a.key^=rhs;\n            uint32_t slot=a.key&mask;')
        if f in ('sweep.hpp','bands.hpp','cyclic-histo.hpp'):
            s=sub(s,'v.u.c-int(v.u.even)','v.width')
            if f!='cyclic-histo.hpp':s=sub(s,'inline void push(U id,Z z){','inline void push(U id,Z z){\n        z.key^=v.rhs;')
            else:s=sub(s,'auto query=[&](U id,Z z){','auto query=[&](U id,Z z){\n            z.key^=v.rhs;')
        (dest/f).write_text(s)
def code():
    s=Path('circulation.cpp').read_text()
    for f in FILES:s=s.replace('#include "'+f+'"','#include "gate/'+f+'"')
    s=sub(s,'struct Extended:Direct{','''#include "gate.hpp"
struct Extended:Direct{
    int par=0;
    gated::Filter filter;
    vector<Vec> original;''')
    s=sub(s,'proj::band::Sorted<D>(matcher).run(c,style);','filter.inject(matcher);proj::band::Sorted<D>(matcher).run(c,style);')
    s=sub(s,'proj::cost::invoke(matcher,t,saved);','''if(filter.rows.size()&&saved.manual!=0&&t>4)throw logic_error("unpriced rule");
            filter.inject(matcher);proj::cost::invoke(matcher,t,saved);''')
    s=sub(s,'double st=elapsed();\n        while(lower<best){','''double st=elapsed();
        bool restricted_weight=false;
        while(lower<best){''')
    s=sub(s,'if(!skip){\n                if(frame.special==5){','''if(!skip){
                filter.select(frame,level,j,z,W,lower,even,par,original,n,k);
                if(!filter.rows.empty())restricted_weight=true;
                if(frame.special==5){''')
    s=sub(s,'usage+=a;tick();','''usage+=a;tick();
            if(!skip)filter.log();''')
    s=sub(s,'if(frame.special==5||(weave&&frame.special<4))d=min(d,W+1);','if(restricted_weight||frame.special==5||(weave&&frame.special<4))d=min(d,W+1);')
    s=sub(s,'if(weave||ballot){','''if(mode=="overHist"){weave=1;style=1;}
        if(mode=="overPrefix"||mode=="overGate"||mode=="overFull"){weave=1;style=1;ballot=1;}
        if(mode=="prefixGate"||mode=="prefixFull"){style=1;ballot=1;}
        if(mode=="cycGate"||mode=="cycFull"){style=1;ballot=2;}
        if(mode=="pairGate"||mode=="pairFull"){paired=true;join=32;calibrated=1;reserve=0;symmetry=2;}
        if(mode=="overGate"||mode=="prefixGate"||mode=="pairGate"||mode=="cycGate")par=1;
        if(mode=="overFull"||mode=="prefixFull"||mode=="pairFull"||mode=="cycFull")par=2;
        if(weave||ballot){''')
    s=sub(s,'Packing mat(generator(),k);','Packing mat(generator(),k);\n            if(par)original=mat.g;')
    Path("gated.cpp").write_text(s)
def driver():
    s=Path("circ.sh").read_text().replace('circulation-','gated-').replace('circulation.cpp','gated.cpp').replace('projected.hpp','gate.hpp gate/*.hpp').replace('circaudit','gateaudit').replace('circrun.py','gaterun.py')
    s=sub(s,'x.MODES=["pair","cycHist","prefixMix","cycleonly","sysStair","sysPlain"]','x.MODES=["pairGate","overPrefix","overFull","prefixGate","cycGate","overHist"]')
    Path('gate.sh').write_text(s)
    Path('gaterun.py').write_text(Path("circrun.py").read_text().replace('circaudit','gateaudit'))
    s=Path("cyclebrute.py").read_text().replace('cycleaudit','gateaudit').replace('cycle.cpp','gated.cpp').replace('forcedcycle','forcedgate')
    s=re.sub('modes=\\[.+?\\]',"modes="+repr(modes),s)
    s=s.replace('9954747','17866156').replace('for y in v.get',"""count['pins']+=len(v.get('pins',{}))
                    for y in v.get""")
    Path('gatebrute.py').write_text(s)
if __name__=='__main__':headers();code();driver()
