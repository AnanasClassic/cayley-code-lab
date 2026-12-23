from xmake import replace as sub
from pathlib import Path
from arcgen import MODES as arc
MODES="intArc intPlain intFinal intRaw intLevel intFixed intCheap intNarrow intWide intMix intBoth intBoost intNull".split()
def build():
    s=Path("arc.cpp").read_text()
    s=sub(s,'struct Extended:Direct{','#include "integerarc.hpp"\nstruct Extended:Direct{')
    s=sub(s,'    void extend(string variant,int B=6){',Path('integer_run.inc').read_text()+'    void extend(string variant,int B=6){')
    s=sub(s,'        if(circular)mode="overFull";', '''        bool integer=mode.rfind("int",0)==0;
        bool must=integer&&mode!="intMix"&&mode!="intBoth"&&mode!="intBoost"&&mode!="intNull";
        if(integer&&mode=="intBoth")circular=true;
        if(circular||integer)mode="overFull";''')
    s=sub(s,'                plan_time+=elapsed()-start;tick();',r'''                budget::Choice pieces;
                bool pick=false;
                if(integer&&(must||estimate>15000000)){
                    int horizon=variant_arc=="intWide"?32:variant_arc=="intNarrow"?9:16;
                    int ablate=variant_arc=="intPlain"?1:variant_arc=="intFinal"?2:variant_arc=="intRaw"?3:0;
                    int div=variant_arc=="intLevel"?1:variant_arc=="intFixed"?2:0;
                    proj::Planner ax(mat,model,*this,(seed+stages)^0xc015669f38a7d654ULL,target,depth,even,[&]{tick();});
                    pieces=budget::build(ax,horizon,ablate,variant_arc!="intCheap",div,21);
                    double factor=variant_arc=="intBoost"?1.5:1.;
                    pick=pieces.valid()&&(must||(variant_arc!="intNull"&&pieces.predicted<factor*frame.cost&&(!ring||pieces.predicted<lanes.predicted)));
                    cout<<"AP "<<target<<" "<<pieces.predicted<<" "<<frame.cost<<" "<<pick<<" "<<pieces.s.a<<" "<<pieces.s.rate<<"\n";
                }
                plan_time+=elapsed()-start;tick();''')
    s=sub(s,'                if(ring&&(force||lanes.predicted<threshold)){',r'''                if(pick&&(must||pieces.predicted<threshold)){
                    cout<<"Z "<<variant<<" "<<estimate<<" "<<producer.plans<<" "<<producer.tried<<" "<<pieces.predicted<<" proj\n";
                    integral(pieces);
                }else if(ring&&(force||lanes.predicted<threshold)){''')
    Path('integer.cpp').write_text(s)
def aux():
    s=Path('arcaudit.py').read_text().replace(repr(arc),repr(arc+MODES))
    s=sub(s,'import gateverify,arcverify','import gateverify,arcverify,integerverify')
    s=sub(s,"if c=='AR':","if c=='IN':extra[-1]['integer']=list(map(int,p))\n        elif c=='AR':")
    s=sub(s,"int(p[3]),int(p[4])])","*map(int,p[3:])])")
    s=sub(s,'0<=sub<=6','0<=sub<=7')
    s=sub(s,'        if sub==6:\n            assert not kind','        if sub==7:\n            assert not kind\n            integerverify.verify(info,v,method)\n        elif sub==6:\n            assert not kind')
    s=sub(s,'if sub==6:pass','if sub in (6,7):pass')
    s=sub(s,'if sub!=6 and method','if sub not in (6,7) and method')
    s=sub(s,'                if sub==6:\n                    assert mode==10','                if sub==7:\n                    assert mode==10\n                    expected=integerverify.check(v,levels,j,t,idx,p,n)\n                elif sub==6:\n                    assert mode==10')
    s=sub(s,'            if sub==6:value=arcverify.lower(v,levels)','            if sub==6:value=arcverify.lower(v,levels)\n            if sub==7:value=integerverify.lower(v,levels)')
    Path('integeraudit.py').write_text(s)
    Path('integerrun.py').write_text(Path("arcrun.py").read_text().replace("arcaudit","integeraudit"))
    s=Path("arc.sh").read_text().replace('arc.cpp','integer.cpp').replace('arc.hpp','arc.hpp integerarc.hpp integerverify.py').replace('arcaudit','integeraudit').replace('arcrun','integerrun').replace('arc-','integer-')
    s=sub(s,'["overFull","arc","arcPlain","arcLoose","arcWide","arcMix"]','["overFull","arc","intArc","intPlain","intFinal","intRaw","intMix"]')
    Path('integer.sh').write_text(s)
    s=Path("arcbrute.py").read_text().replace('arcaudit','integeraudit').replace('forcedarc','forcedinteger').replace('arc.cpp','integer.cpp')
    s=sub(s,'for m in '+repr(arc[:7])+":",'for m in '+repr(MODES[:9])+":")
    s=s.replace("if v['special']==6:","if v['special']==7:")
    Path('integerbrute.py').write_text(s)
if __name__=="__main__":build();aux()
