from pathlib import Path
from xmake import replace as sub
def build():
    s=Path("companion.hpp").read_text()
    s=sub(s,'struct Walk:Scan{','''#include "pjoin.inc"
struct Walk:Scan{
    int style=0,tilt=0;
    Bits zone;
    PairBins bins;''')
    s=sub(s,'        vector<Bits> z(c.k);','''        if(style&4)stable_partition(columns.begin(),columns.end(),[&](int i){return !zone.at(i);});
        vector<Bits> z(c.k+2);''')
    s=sub(s,'        vector<Bits> residue(M);','        vector<Bits> residue(M+2);')
    s=sub(s,'                if(w<best||debug)record(b,w,outside);','''                if(w<best||debug){
                    if(outside<0){
                        outside=0;
                        for(int l=0;l<D;l++)outside+=pop(b.w[l]&~pr.set.w[l]);
                    }
                    record(b,w,outside);
                }''')
    s=sub(s,'        alignas(64) U visible[N];','''        if(style&1){
            if(copies!=1||M!=c.k)throw logic_error("lifts");
            bins.setup(M,t,style,tilt,width,seed);
        }
        alignas(64) U visible[N];''')
    s=sub(s,'                    if(!residue[i].at(u))continue;','''                    if(!residue[i].at(u))continue;
                    if((style&4)&&!zone.at(f[i])&&zone.at(r[u]))continue;''')
    s=sub(s,'                U v=residue[i].slice(off);','''                if((style&1)&&!(style&8))continue;
                U v=residue[i].slice(off);''')
    s=sub(s,'            comparisons+=M+bin(M);','''            if(!(style&1)||(style&8))comparisons+=M+bin(M);
            if(style&1){
                bins.pass<D>(t,residue,z,inspect,debug);
                comparisons+=8LL*bin(M-M/2+1);
            }''')
    Path('bigger.hpp').write_text(s)
    s=Path('protect.hpp').read_text().replace('"companion.hpp"','"bigger.hpp"')
    s=sub(s,'    double end=0;','''    double end=0;
    int style=0,tilt=0;''')
    s=sub(s,'        if(desc.rfind("e-",0)!=0)return;', '''        bool more=desc.rfind("f-",0)==0;
        if(!more&&desc.rfind("e-",0)!=0)return;''')
    s=sub(s,'        if(!opt||view<0','''        if(more){
            opt>>style>>tilt;tilt-=5;
            if(style<0||style>=16||tilt<-4||tilt>4||(style&1&&(view<1||view==3||remaining<32)))throw logic_error("pair projection");
        }
        if(!opt||view<0''')
    s=sub(s,'            w.run(steps,12,cut,move);','''            w.style=style;w.tilt=tilt;w.zone=t;
            w.run(steps,12,cut,move);
            auto &a=w.bins;
            cout<<"F pairs "<<batch<<" "<<style<<" "<<tilt<<" "<<a.addr<<" "<<a.span<<" "<<a.threshold<<" "<<a.asked<<" "<<a.pushed<<" "<<a.filled<<" "<<a.miss<<" "<<a.passed<<" "<<a.pattern<<" "<<w.swaps<<char(10);''')
    Path('lifted.hpp').write_text(s)
    s=Path('protect.cpp').read_text().replace('"protect.hpp"','"lifted.hpp"')
    Path('liftedsearch.cpp').write_text(s)
if __name__=="__main__":build()
