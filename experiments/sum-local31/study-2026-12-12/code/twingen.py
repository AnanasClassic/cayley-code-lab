from pathlib import Path
from xmake import replace
MODES=['pair','pairnull','pairThree','pairOne','pairEq','pairDP','pairEqThree','pairEqDP']
def main():
    s=Path('roof.cpp').read_text()
    s=replace(s,'        if(join>=0){variant="steady";border=reserve;}', '''        bool paired=mode=="pair"||mode=="pairnull"||mode=="pairThree"||mode=="pairEq"||mode=="pairOne"||mode=="pairDP"||mode=="pairEqThree"||mode=="pairEqDP";
        if(paired){
            join=mode=="pairThree"||mode=="pairEqThree"?33:mode=="pairOne"?31:mode=="pairDP"||mode=="pairEqDP"?37:32;
            calibrated=1;reserve=mode.rfind("pairEq",0)==0;symmetry=2;
        }
        if(join>=0){variant="steady";border=reserve;}''')
    s=replace(s,'                if(!orbitplan.valid()||symmetry<4)frame=producer.obtain(usepar,uniform);','''                if(paired&&period){
                    // Retain every ordinary plan. Search only for an additional
                    // affine image, using a distinct deterministic random stream.
                    proj::Planner more(mat,model,*this,(seed+stages)^0x3c476c87bc4ULL,target,depth,even,[&]{tick();});
                    auto candidate=orbit::select(more,period,true,true,orbitplan.value,true);
                    cout<<"B "<<target<<" "<<period<<" "<<orbitplan.value<<" "<<candidate.value<<" "<<candidate.S<<" "<<candidate.image.rk<<" "<<candidate.image.patterns<<"\\n";
                    if(mode!="pairnull"&&candidate.valid()&&candidate.value<orbitplan.value)orbitplan=std::move(candidate);
                }
                if(!orbitplan.valid()||symmetry<4)frame=producer.obtain(usepar,uniform);''')
    Path('twin.cpp').write_text(s)
    r=Path('roofaudit.py').read_text()
    r=replace(r,'MODES=OPTIONS+list(CHOICES)','from twingen import MODES as PAIR\nMODES=OPTIONS+list(CHOICES)+PAIR')
    r=replace(r,'choice=[];pin=None;orbit=None','choice=[];pin=None;orbit=None;comparison=[]')
    r=replace(r,"        if c=='O':","""        if c=='B':
            comparison.append([*map(int,p[:2]),*map(float,p[2:4]),*map(int,p[4:])])
        elif c=='O':""")
    r=replace(r,'x.update(windows=extra,seq=sequence,choice=choice)','x.update(windows=extra,seq=sequence,choice=choice,comparison=comparison)')
    Path('twinaudit.py').write_text(r)
    r=Path('roofrun.py').read_text().replace('import roofaudit as exaudit','import twinaudit as exaudit')
    Path('twinrun.py').write_text(r)
    r=Path('roof.sh').read_text().replace('dst=build/roof-', 'dst=build/twin-').replace('roof.cpp','twin.cpp').replace('roofaudit','twinaudit').replace('roofrun','twinrun')
    r=r.replace('["adapt","orbfull","oldprice","orbrequired"]','["pair","pairnull","pairEq","pairThree","orbdual"]')
    r=r.replace('twinaudit.py quotient.py','twinaudit.py quotient.py twingen.py roofgen.py')
    Path('twin.sh').write_text(r)
    r=Path('roofmac.py').read_text().replace("""                    from quotient import project""","""                    if 'windows'not in r:continue
                    from quotient import project""")
    Path('twinmac.py').write_text(r)
if __name__=='__main__':main()
