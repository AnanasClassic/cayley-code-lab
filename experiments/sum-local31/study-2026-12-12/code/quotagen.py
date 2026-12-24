from pathlib import Path
from xmake import replace as sub
def build():
    s=Path("bundle.cpp").read_text()
    s=sub(s,'struct Bundle: Matched', '#include "quotalaw.hpp"\nstruct Bundle: Matched')
    s=sub(s,'    template<int D> void synchronize()',Path("quota.inc").read_text()+'\n    template<int D> void synchronize()')
    s=sub(s,'        int count=0;for(int i=0;i<k;i++)if(!fixedrow[i])mobile[count++]=i;', '''        if(scheme>=8)arrange_quota<D>();
        int count=0;for(int i=0;i<k;i++)if(!fixedrow[i])mobile[count++]=i;''')
    s=sub(s,'            if(scheme==7){','            if(scheme>=8)move_alloc<D>();\n            else if(scheme==7){')
    s=sub(s,'scheme>7','scheme>18')
    s=sub(s,'r<80||r>512','r<80||r>1024')
    s=sub(s,'else dispatch<8>();','else if(r<=512)dispatch<8>();else dispatch<16>();')
    s=sub(s,'patterns();singles_pairs();detect();','patterns();singles_pairs();detect();configure_alloc();')
    s=sub(s,'        restartEvery=2048;','''        restartEvery=2048;
        if(getenv("MIX_EVERY"))restartEvery=stoi(getenv("MIX_EVERY"));
        if(restartEvery<1)throw logic_error("restart period");''')
    s=sub(s,'if(checks!=1LL*k*(k+1)/2+grades[2]','if(checks!=obligatory+1LL*k*(k+1)/2+grades[2]')
    s=sub(s,'        cout<<"F label "', '''        cout<<"F laws "<<lambda<<" "<<ratio_quota<<" "<<mean_word<<" "<<schedule_count<<" "<<missed<<" "<<overlap<<" "<<obligatory<<" "<<marks<<" "<<restartEvery<<char(10);
        cout<<"F label "''')
    return s
if __name__=="__main__":Path("allocationwalk.cpp").write_text(build())
