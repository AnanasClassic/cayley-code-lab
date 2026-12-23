from pathlib import Path
from xmake import replace as sub
def main():
    s=Path("policy.cpp").read_text()
    s=sub(s,'#include <numeric>','#include <numeric>\n#if defined(__BMI2__)\n#include <immintrin.h>\n#endif')
    s=sub(s,'#include "family.inc"','#include "family.inc"\n#include "fold.inc"')
    s=sub(s,'        graph(seed);','        graph(seed);\n        config(method,seed);')
    s=sub(s,'        choose(0);singles_pairs();','''        rescale();
        int attempts=steps;steps=0;choose(0);steps=attempts;
        if(slots)fill(table,table+B,U(0));
        singles_pairs();''')
    t=Path("temper.cpp").read_text()
    walk=t[t.index('    template<int W> inline void walk()'):t.index('    inline void check4(')]
    walk=walk.replace('exp(beta*q/(100.*S))','exp(double(beta)*tune*q/(10000.*S))')
    s=sub(s,'    double wall_target=0.;',walk+'    double wall_target=0.;')
    s=sub(s,'''            if(!kind)projection<0>();
            else if(kind==1)full<false>();
            else full<true>();''','''            if(r<=128)batch<2>();else if(r<=256)batch<4>();else if(r<=512)batch<8>();else batch<16>();''')
    s=sub(s,'        stats();cout<<"B "','        finish();stats();cout<<"B "')
    s=sub(s,'int main(int argc,char**argv){','#ifndef FOLD_LIBRARY\nint main(int argc,char**argv){')
    s=sub(s,'seed,stod(argv[5]),wall+90','seed,stod(argv[5])!=0?stod(argv[5]):now(),wall+90')
    s=s.rstrip()+'\n#endif\n'
    Path('fold.cpp').write_text(s)
if __name__=="__main__":main()
