from pathlib import Path
from xmake import replace
MODES=['jointFree','joint3','jointFree4','joint4','priceFree','price3','sweepFree','sweep3','histFree','hist3','soloFree','solo3']
def main():
    s=Path("mergecost.hpp").read_text()
    s=s[s.index("    template<bool Reference"):s.index("\n};\ntemplate<int D>")]
    s=replace(s,"Choice solve()const","Choice restricted(int first,int last)const")
    s=replace(s,"if(j<=8&&k<=8){","if(j>=first&&j<=last&&j<=8&&k<=8){")
    Path("range-solve.inc").write_text(s+'\n')
    s=Path("band.cpp").read_text()
    s=replace(s,'#include "bandplan.hpp"','#include "bandplan.hpp"\n#include "ranks.hpp"')
    s=replace(s,'saved=proj::cost::choose_plan(u,t,action,D);','''saved=proj::cost::ranked(u,t,action,D);
                if(action>=50){other_cost+=min(1e40,saved.predicted);calls_both++;}''')
    s=replace(s,'    int action=0;', '    int action=0,calls_both=0;double other_cost=0.;')
    s=replace(s,'        if(join>=0){variant="steady";border=reserve;}', '\n'.join('        if(mode=="'+m+'"){join='+str(i+50)+';calibrated=1;reserve=0;symmetry=2;paired=true;}'for i,m in enumerate(MODES))+'\n        if(join>=0){variant="steady";border=reserve;}')
    s=replace(s,'        cout<<"R "<<(timeout?', '''        cout<<"PRICE "<<calls_both<<" "<<other_cost<<"\\n";
        cout<<"R "<<(timeout?''')
    Path('ranked.cpp').write_text(s)
    r=Path('bandaudit.py').read_text()
    r=replace(r,"MODES=OPTIONS+list(CHOICES)+PAIR+BAND","from rankgen import MODES as JOINT\nMODES=OPTIONS+list(CHOICES)+PAIR+BAND+JOINT")
    r=replace(r,"        if c=='BA':","""        if c=='PRICE':paired_price=[int(p[0]),float(p[1])]
        elif c=='BA':""")
    r=replace(r,'extra_paths=extra_paths)','extra_paths=extra_paths,paired_price=paired_price)')
    r=replace(r,"                assert expected==(build,look,peak)","""                if mode==9 and p>=50:
                    assert method==JOINT[p-50]
                    vec=v['decision'][str(idx)][2:2+t]
                    active=[k for k in range(t-1)if vec[k]>0 and vec[k+1]<m-t+1]
                    assert active and (p%2==0 or len(active)<=(4 if p==53 else 3))
                    if 56<=p<=59:
                        rules=v['decision'][str(idx)][2+t:]
                        for k in active:
                            L=comb(k+vec[k],k+1);R=comb(m-k-1-vec[k+1],t-k-1)
                            assert rules[k]==int(R<L)+2*int(p>=58)
                assert expected==(build,look,peak)""")
    Path('rankaudit.py').write_text(r)
    r=Path('bandrun.py').read_text().replace('import bandaudit as exaudit','import rankaudit as exaudit')
    Path('rankrun.py').write_text(r)
    r=Path('band.sh').read_text().replace('dst=build/band-', 'dst=build/rank-').replace('band.cpp','ranked.cpp').replace('bandaudit','rankaudit').replace('bandrun','rankrun').replace('bandverify.py','bandverify.py rankgen.py ranks.hpp range-solve.inc')
    r=r.replace('["pair","overlap","overlapraw","cycleonly","concert"]','["jointFree","joint3","price3","hist3","sweepFree"]')
    Path('rank.sh').write_text(r)
if __name__=='__main__':main()
