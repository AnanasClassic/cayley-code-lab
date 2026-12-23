from pathlib import Path
from xmake import replace as sub
def build():
    s=Path('allocationwalk.cpp').read_text()
    s=sub(s,'struct Bundle: Matched', '#include "projective.hpp"\nstruct Bundle: Matched')
    s=sub(s,'    template<int D> void synchronize()',Path("projective.inc").read_text()+'\n    template<int D> void synchronize()')
    s=sub(s,'if(scheme>=8)arrange_quota<D>();','if(scheme>=20)arrange_blocks<D>();else if(scheme>=8)arrange_quota<D>();')
    s=sub(s,'if(scheme>=8)move_alloc<D>();','if(scheme>=20)move_blocks<D>();else if(scheme>=8)move_alloc<D>();')
    s=sub(s,'scheme>18','scheme>68||scheme==19')
    s=sub(s,'detect();configure_alloc();','detect();if(scheme>=20)configure_projective();else configure_alloc();')
    s=sub(s,'        cout<<"F laws "', '''        cout<<"F geo "<<geo.dims<<" "<<active0<<" "<<geo.parts.size()<<" "<<geo.nontrivial<<" "<<geo.bad<<" "<<mixed_initial<<" "<<whole_initial<<" "<<marks_total<<" "<<chunk_requested<<" "<<chunk_ok<<" "<<opt_tau<<" "<<gtarget<<" "<<gcost<<char(10);
        cout<<"F laws "''')
    return s
if __name__=="__main__":Path("projective.cpp").write_text(build())
