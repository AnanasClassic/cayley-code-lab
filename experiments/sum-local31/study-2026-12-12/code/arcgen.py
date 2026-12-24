"""Add an arbitrary cyclic order of all coordinates, servicing every origin."""
from xmake import replace as sub
from pathlib import Path
MODES="arc arcPlain arcLoose arcFixed arcShort arcWide arcMix arcTry arcHalf arcBoost".split()
def cpp():
    s=Path("gated.cpp").read_text()
    s=sub(s,'struct Extended:Direct{','#include "arc.hpp"\nstruct Extended:Direct{')
    s=sub(s,'    void extend(string variant,int B=6){',Path('arc_run.inc').read_text()+'    void extend(string variant,int B=6){')
    s=sub(s,'        string mode=variant;', '''        string mode=variant;
        bool circular=mode.rfind("arc",0)==0;
        bool force=circular&&mode!="arcMix"&&mode!="arcTry"&&mode!="arcHalf"&&mode!="arcBoost";
        if(circular)mode="overFull";''')
    s=sub(s,'                plan_time+=elapsed()-start;tick();',r'''                arc::Choice lanes;
                bool ring=false;
                if(circular&&(force||estimate>15000000)){
                    int horizon=variant_arc=="arcShort"?8:variant_arc=="arcWide"?28:15;
                    int rule=variant_arc=="arcPlain"?1:variant_arc=="arcLoose"?2:0;
                    proj::Planner ax(mat,model,*this,(seed+stages)^0xc015669f38a7d654ULL,target,depth,even,[&]{tick();});
                    lanes=arc::build(ax,horizon,rule,variant_arc=="arcFixed");
                    double factor=variant_arc=="arcHalf"?.55:variant_arc=="arcBoost"?1.8:1.;
                    ring=lanes.valid()&&(force||(variant_arc!="arcTry"&&lanes.predicted<factor*frame.cost));
                    cout<<"AP "<<target<<" "<<lanes.predicted<<" "<<frame.cost<<" "<<ring<<" "<<lanes.a<<"\n";
                }
                plan_time+=elapsed()-start;tick();''')
    s=sub(s,'        string mode=variant;','        string mode=variant,variant_arc=variant;')
    s=sub(s,'                if(frame.units.empty()||(adaptive',r'''                if(ring&&(force||lanes.predicted<threshold)){
                    cout<<"Z "<<variant<<" "<<estimate<<" "<<producer.plans<<" "<<producer.tried<<" "<<lanes.predicted<<" proj\n";
                    circle(lanes);
                }else if(frame.units.empty()||(adaptive''')
    Path('arc.cpp').write_text(s)
if __name__=="__main__":cpp()
def auxiliary():
    s=Path("gateaudit.py").read_text()
    s=sub(s,'import gateverify','import gateverify,arcverify\nMODES+='+repr(MODES))
    s=sub(s,"if c=='GA':","if c=='AR':extra[-1]['arc']=list(map(int,p))\n        elif c=='AP':extra_paths.append([int(p[0]),float(p[1]),float(p[2]),int(p[3]),int(p[4])])\n        elif c=='GA':")
    s=sub(s,'0<=sub<=5','0<=sub<=6')
    s=sub(s,'if sub==5:',"if sub==6:\n            assert not kind\n            arcverify.verify(info,v,method)\n        elif sub==5:")
    s=sub(s,'if sub in (4,5):','if sub==6:pass\n        elif sub in (4,5):')
    s=sub(s,'if mode==10:expected=check','if sub==6:\n                    assert mode==10\n                    expected=arcverify.check(v,levels,j,t,idx,p,n)\n                elif mode==10:expected=check')
    s=sub(s,"'overGate', 'overFull']):value=","'overGate', 'overFull']+"+repr(MODES)+"):value=")
    s=sub(s,'            if kind==2:value=',"            if sub==6:value=arcverify.lower(v,levels)\n            if kind==2:value=")
    s=sub(s,'                expected_rows=gateverify.derive(v,levels,j,lb,ccol,kk,even,method)',"                expected_rows=gateverify.derive(v,levels,j,lb,ccol,kk,even,'overFull' if sub!=6 and method in "+repr(MODES)+" else method)")
    Path('arcaudit.py').write_text(s)
    Path('arcrun.py').write_text(Path("gaterun.py").read_text().replace("gateaudit","arcaudit"))
    s=Path("gate.sh").read_text().replace('gated.cpp','arc.cpp').replace('gate.hpp','gate.hpp arc.hpp arcverify.py').replace('gateaudit','arcaudit').replace('gaterun','arcrun').replace('gated-','arc-')
    s=sub(s,'["pairGate","overPrefix","overFull","prefixGate","cycGate","overHist"]','["overFull","arc","arcPlain","arcLoose","arcWide","arcMix"]')
    Path('arc.sh').write_text(s)
    s=Path("gatebrute.py").read_text().replace('gateaudit','arcaudit').replace('forcedgated','forcedarc').replace('forcedgate','forcedarc').replace('gated.cpp','arc.cpp')
    s=s.replace("            for m in modes:",'            for m in '+repr(MODES[:7])+":")
    s=s.replace("if v['special']==5:","if v['special']==6:")
    Path('arcbrute.py').write_text(s)
if __name__=="__main__":auxiliary()
