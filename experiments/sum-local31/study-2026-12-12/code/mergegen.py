from pathlib import Path
from xmake import replace
def build():
    txt=Path('sweep.cpp').read_text()
    txt=replace(txt,'#include "sweep.hpp"','#include "pairselect.hpp"')
    txt=replace(txt,'Bits sol;', 'Bits sol;cost::Decision cut;')
    txt=replace(txt,'if(a.mode>=20)','''if(a.mode>=30){
                cut=cost::choose_plan(r,a.t,a.mode,D);cost::invoke(v,a.t,cut);
            }else if(a.mode>=20)''')
    txt=replace(txt,'cout<<"Y "', '''if(a.mode>=30){
        cout<<"A "<<cut.manual<<" "<<cut.atoms<<" "<<cut.residual<<" "<<cut.predicted<<" "<<cut.cuts.price;
        for(int j=1;j<=a.t;j++)cout<<" "<<cut.cuts.b[j];
        for(int j=1;j<a.t;j++)cout<<" "<<cut.cuts.rule[j];
        cout<<"\\n";
    }
    cout<<"Y "''')
    txt=replace(txt,'if(a.mode%10==6)','if(a.mode<30&&a.mode%10==6)')
    Path('mergetest.cpp').write_text(txt)
if __name__=='__main__':build()
