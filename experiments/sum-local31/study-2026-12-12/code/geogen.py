from pathlib import Path
from xmake import replace as sub
def replace_region(s,x,y,t):
    l=s.index(x);r=s.index(y,l+1)
    return s[:l]+t+s[r:]
def core():
    s=Path("projective.cpp").read_text()
    s=s[s.index('#include "quotalaw.hpp"'):s.index('#ifndef BUNDLE_LIBRARY')]
    s=sub(s,'#include "projective.hpp"','#include "geoblocks.hpp"')
    s=replace_region(s,'    LocalStructure geo;','    void install_active',Path("geoinit.inc").read_text())
    l=s.index('    template<int D>void arrange_blocks')
    s=s[:l]+replace_region(s[l:],'        vector<LocalStructure::Basis> base','        vector<int> rows(classes',Path("geoplan.inc").read_text())
    s=sub(s,'locmode>=3&&locmode<=7','((locmode>=3&&locmode<=7)||locmode==9)')
    s=sub(s,'    void start_search(string desc){','''    void start_search(string desc){
        auto start=desc.find('@');
        if(start!=string::npos){
            string q=desc.substr(start+1);desc.resize(start);
            replace(q.begin(),q.end(),'.',' ');
            istringstream opt(q);
            opt>>period0;
            if(!opt)throw logic_error("block restart period");
            if(opt>>signal){
                if(signal<0||signal>1)throw logic_error("signal policy");
            }
        }''')
    s=sub(s,'nm!="w"||scheme<0||scheme>68||scheme==19','nm!="m"||scheme<20||scheme>69')
    s=sub(s,'patterns();singles_pairs();detect();if(scheme>=20)configure_projective();else configure_alloc();','patterns();singles_pairs();if(!analyzed)inspect({},4);configure_projective();')
    s=sub(s,'restartEvery=2048;','restartEvery=period0;')
    s=sub(s,'sig[i]=a[i].slice(off+width);','sig[i]=a[i].slice(off+width)&signalmask;')
    s=sub(s,'rwidth-width-63','rwidth-width-signalbits+1')
    s=sub(s,'<<L<<" "<<actual','<<L<<" "<<signalbits')
    return s
def assemble(s):
    v=Path("general.cpp").read_text()
    v=sub(v,'// Self-contained C++17 implementation. Built with suitegen.py.',
          '// C++17 search on H. Prepared from the general solver using geogen.py.')
    v=sub(v,'struct Recipe{',s+'\nstruct Recipe{')
    v=sub(v,'string dense,walk,local;','string dense,walk,local,smallblock;\n    int cutoff=3,order=6,prefer=0;')
    v=sub(v,'throw runtime_error("invalid policy");','''throw runtime_error("invalid policy");
        auto pos=local.find('|');
        if(pos!=string::npos){
            string v=local.substr(pos+1);local.resize(pos);
            replace(v.begin(),v.end(),'|',' ');
            istringstream d(v);
            d>>smallblock>>cutoff>>order>>prefer;
            if(!d||order<2||order>6||cutoff<0||cutoff>100||prefer<0||prefer>5)
                throw runtime_error("bad local block rule");
        }''')
    v=sub(v,'        if(sparse&&plan.walk!="none"){','''        if(!plan.smallblock.empty()&&k<=512&&k>=22){
            auto q=project<Bundle>();
            q->inspect(rel.detected,plan.order);
            int expansion=q->geo.real-q->geo.dims;
            bool apply=expansion>0&&expansion*100>=plan.cutoff*q->geo.real;
            if(plan.prefer==1&&sparse)apply=false;
            if(plan.prefer==2&&via==1)apply=false;
            if(plan.prefer==3&&q->geo.bad>n/10)apply=false;
            if(plan.prefer==4&&q->active0<80)apply=false;
            if(plan.prefer==5)apply=true;
            if(apply){
                strategy=plan.smallblock;tag();q->start_search(strategy);return;
            }
        }
        if(sparse&&plan.walk!="none"){''')
    v=sub(v,'        else s->run(Recipe(arg),seed);','''        else if(arg.rfind("m-",0)==0)s->project<Bundle>()->start_search(arg);
        else s->run(Recipe(arg),seed);''')
    return v
if __name__=="__main__":Path("matroid.cpp").write_text(assemble(core()))
