from pathlib import Path
import re
def build():
    # Keep the original N=512 binary for short inputs. Compile an extra
    # version with longer parity vectors. Packed left-pair ids still
    # require k <= 512 in both binaries.
    files=set()
    def read(name):
        if name in files:return ''
        files.add(name);s=Path(name).read_text().replace('#pragma once\n','')
        s=re.sub(r'^#include "([^"]+)"\s*$',lambda m:read(m[1]),s,flags=re.M)
        if name=='engine.hpp':
            for old,new,num in [('N=512','N=1024',1),('w[8]','w[16]',1),('&7]','&15]',1),('i<8;i++','i<16;i++',2),('l<8;l++','l<16;l++',1)]:
                assert s.count(old)==num,old;s=s.replace(old,new)
        if name=='main.cpp':
            s=s.replace('        if(width==0)', '        if(x.k>512)throw runtime_error("packed ids require k<=512");\n        if(width==0)')
        return '\n// '+name+'\n'+s+'\n'
    Path('modelwide.cpp').write_text(read('main.cpp'))
if __name__=="__main__":build()
