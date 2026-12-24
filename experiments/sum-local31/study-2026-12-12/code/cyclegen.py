"""Generate self-contained snapshots from the frozen BANDDEV study."""
from pathlib import Path
from xmake import replace as sub
MODES="sysStair cycHist cycHybrid prefixMix prefixStrict prefixFree cycRawHist sysPlain".split()
def main():
    s=Path("bandplan.hpp").read_text()
    s=sub(s,'staircase(Planner&p,int z)','staircase(Planner&p,int z,bool sys=false)')
    s=sub(s,'if(m%ell&&m!=p.k&&m!=high)continue;', '''if(sys){
            if(m==p.k&&((m+ell-1)/ell)*p.W/z<=min(16,m))menu.push_back({1.,m});
            continue;
        }
        if(m%ell&&m!=p.k&&m!=high)continue;''')
    s=sub(s,'attempt<7','attempt<(sys?96:7)')
    s=sub(s,'if(p.k-a.rank>MAXTAIL','if(sys&&a.rank!=p.k)continue;\n            if(p.k-a.rank>MAXTAIL')
    s=sub(s,'double actual=stairs_cost','double actual=sys?1.:stairs_cost')
    Path("cycleplan.hpp").write_text(s)
    src=Path("direct.cpp").read_text()
    body=src[src.index('    template<int D> inline void last2'):src.index('    template<int D> void choose_exact')]
    body=sub(sub(body,'void last2','void stair_last'),'int m,int w,Vec msg','int cnt,int w,Vec msg')
    body=sub(body,'        int cnt=bin(m);\n        work(cnt);\n','')
    patch=Path('cyclic-direct.inc').read_text().replace('System A;','System A{};')
    s=Path("band.cpp").read_text()
    s=sub(s,'#include "bandplan.hpp"','#include "cycleplan.hpp"\n#include "cyclic-histo.hpp"')
    s=sub(s,'    int action=0;', '    int action=0,style=0;\n'+body+patch)
    s=sub(s,'proj::band::Search<D>(matcher).run(c);','proj::band::Sorted<D>(matcher).run(c,style);')
    s=sub(s,'if(ballot!=3)bounds','if(ballot!=3&&ballot!=7)bounds')
    s=sub(s,'                    if(c.ok){','                    if(c.ok||(frame.special==5&&ballot>=6)){')
    s=sub(s,'a=x.out.size()<=64?restricted<1>(u,c):restricted<2>(u,c);',
          '''if(frame.special==5&&ballot>=6)a=x.out.size()<=64?systematic<1>(u,c):systematic<2>(u,c);
                        else a=x.out.size()<=64?restricted<1>(u,c):restricted<2>(u,c);''')
    s=sub(s,'        if(weave||ballot){','''        if(mode=="sysStair")ballot=6;
        if(mode=="sysPlain")ballot=7;
        if(mode=="cycHist"){ballot=2;style=1;}
        if(mode=="cycHybrid"){ballot=2;style=2;}
        if(mode=="prefixMix"){ballot=1;style=2;}
        if(mode=="prefixStrict"){ballot=4;style=2;}
        if(mode=="prefixFree"){ballot=1;style=1;}
        if(mode=="cycRawHist"){ballot=3;style=1;}
        if(weave||ballot){''')
    s=sub(s,'staircase(fresh,period)','staircase(fresh,period,ballot>=6)')
    s=sub(s,'force_stairs=ballot==2||ballot==3;', 'force_stairs=ballot==2||ballot==3||ballot>=6;')
    Path("cycle.cpp").write_text(s)
    s=Path("bandverify.py").read_text()
    s=sub(s,'rule in (1,2,3,4,5)','rule in (1,2,3,4,5,6,7)')
    s=sub(s,'if rule==3 and (not t','if rule in (3,7) and (not t')
    s=sub(s,'    if rule in (1,3)', '''    if rule>=6:
        assert v['special']==5 and m==v['sets'][j][1]
        assert v['steps'][idx][8:11]==[0,pairs,pairs]
        return (0,0,0)
    if rule in (1,3)''')
    Path("cycleverify.py").write_text(s)
    s=Path("bandaudit.py").read_text()
    s=sub(s,'from bandverify','from cyclegen import MODES as CYCLIC\nfrom cycleverify')
    s=sub(s,'+PAIR+BAND','+PAIR+BAND+CYCLIC')
    s=sub(s,'if t>=2:assert comp>=match','if t>=2 and not(mode==10 and p>=6):assert comp>=match')
    Path("cycleaudit.py").write_text(s)
    s=Path("bandrun.py").read_text().replace('import bandaudit','import cycleaudit')
    Path("cyclerun.py").write_text(s)
    s=Path("band.sh").read_text()
    for a,b in [('dst=build/band','dst=build/cycle'),('band.cpp','cycle.cpp'),('bandrun','cyclerun'),('bandaudit','cycleaudit'),('bandplan','cycleplan'),('bandverify.py','cycleverify.py cyclegen.py cyclic-histo.hpp')]:
        s=s.replace(a,b)
    s=sub(s,'["pair","overlap","overlapraw","cycleonly","concert"]','["pair","cycHist","prefixMix","cycleonly","sysStair","sysPlain"]')
    Path("cycle.sh").write_text(s)
    s=Path("bandscheck.cpp").read_text().replace('"bands.hpp"','"cyclic-histo.hpp"')
    s=s.replace('band::Search<','band::Sorted<').replace('run(c);','run(c,1);')
    Path("cyclecheck.cpp").write_text(s)
    s=Path("bandbrute.py").read_text().replace('bandaudit','cycleaudit').replace('forcedband','forcedcycle').replace('"band.cpp"','"cycle.cpp"')
    s=sub(s,"modes=['cycleplain','cycleonly','cyclepair','concert']","modes=['cycleplain','cycleonly','cyclepair','sysStair','sysPlain','cycHist','cycHybrid','cycRawHist','prefixMix','prefixFree']")
    s=sub(s,'if v[\'special\']==5:count[\'stairs\']+=1',"""if v['special']==5:
                        count['stairs']+=1;count['stairs_'+m]+=1""")
    s=s.replace('range(240)','range(312)').replace('9954733','9954747')
    Path("cyclebrute.py").write_text(s)
if __name__=="__main__":main()
