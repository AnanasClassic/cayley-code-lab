"""Generate large full-word buffers without changing the historical controls."""
from pathlib import Path
w=Path('engine.hpp').read_text().replace('constexpr int N=512','constexpr int N=1024').replace('U w[8]','U w[16]').replace('(b+1)&7','(b+1)&15').replace('i<8;i++','i<16;i++').replace('l<8;l++','l<16;l++')
# Keep all very light ties in a separate log; these can expose different orbits.
w=w.replace('if(w>=best)return;', 'if(w>=best && w>tie_limit)return;')
w=w.replace('if(w<best)output(', 'if(w<best || w<=tie_limit)output(').replace('int n=0,r=0,k=0,best=0;', 'int n=0,r=0,k=0,best=0,tie_limit=0;')
w=w.replace('        best=w;','''        if(w>=best){
            cout<<"Y "<<t<<" "<<w;
            for(int j=0;j<n;j++)if(x.at(j))cout<<" "<<j+1;
            cout<<"\\n";return;
        }
        best=w;''')
Path('wide.hpp').write_text(w)
s=Path('sweep.cpp').read_text().replace('#include "engine.hpp"','#include "wide.hpp"')
s=s.replace('else for(int i=0;i<steps;i++)exchange<8>();','else if(r<=512){for(int i=0;i<steps;i++)exchange<8>();} else for(int i=0;i<steps;i++)exchange<16>();')
s=s.replace('s->solve(argv[2]);','if(getenv("TIES"))s->tie_limit=atoi(getenv("TIES"));\n        s->solve(argv[2]);')
Path('wide.cpp').write_text(s)
