from xmake import replace as sub
from pathlib import Path
def main():
    s=Path("blendmeter.cpp").read_text().replace('Blend','Aid').replace('BLEND_','AID_')
    s=s[:s.index('    template<int D,int K,int P>inline void stream()')]+'#include "aid.inc"\n'+s[s.index('    void start_search(string desc)'):]
    s=sub(s,'opt>>nm>>pad','opt>>nm>>policy>>bonus>>pad')
    s=sub(s,'nm!="b"','nm!="a"||policy<0||policy>4||fifo!=1||family!=1||keep!=0||pad!=3||bonus<0||bonus>50')
    s=sub(s,'        stats();','''        stats();
        cout<<"F aid "<<policy<<" "<<bonus<<char(10);''')
    Path("aid.cpp").write_text(s)
    t=Path("duo.sh").read_text().replace("duo","aid").replace("j_scalar","a_scalar")
    Path("aid.sh").write_text(t)
if __name__=="__main__":main()
