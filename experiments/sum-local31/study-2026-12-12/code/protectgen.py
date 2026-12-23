from pathlib import Path
from xmake import replace as sub
def main():
    s=Path("locks.cpp").read_text()
    s=sub(s,'#include "localbasis.hpp"','#include "localbasis.hpp"\n#include "protect.hpp"')
    s=sub(s,'    void execute_l(string desc,U seed){','    void execute_l(string desc,U seed){\n        opposite::Protect hedge;hedge.read(desc);')
    s=sub(s,'            if(!pick.closure)style=0;','''            if(!pick.closure)style=0;
            else hedge.before(*this,pick,seed,check,end_time);''')
    s=sub(s,'        freecount=k-int(pick.columns.size());','''        cout<<"F hedge "<<hedge.view<<" "<<hedge.mode<<" "<<hedge.remaining<<" "<<hedge.batches<<" "<<hedge.steps<<" "<<hedge.cut<<" "<<best<<" "<<elapsed()<<char(10);
        freecount=k-int(pick.columns.size());''')
    Path('protect.cpp').write_text(s)
if __name__=="__main__":main()
