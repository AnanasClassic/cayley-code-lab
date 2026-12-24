from xmake import replace as sub
from pathlib import Path
def main():
    s=Path("blendmeter.cpp").read_text().replace('Blend','DualIndex').replace('BLEND_','DUO_')
    s=sub(s,'z=ids[addr]','z=which[addr]')
    s=s[:s.index('    template<int D,int K,int P>inline void stream()')]+'#include "duo.inc"\n'+s[s.index('    template<int D>void dispatch()'):]
    s=s[:s.index('        else if(chunklog==2')]+'''        else if(chunklog==3&&way==4)search<D,8,2>();
        else if(chunklog==4&&way==5)search<D,16,2>();
        else if(chunklog==5&&way==6)search<D,32,2>();
'''+s[s.index('        else if(chunklog==3&&way==5'):]
    s=sub(s,'opt>>nm>>pad','opt>>nm>>engine>>pad')
    s=sub(s,'nm!="b"','nm!="j"||engine<0||engine>4||fifo!=1||family!=1')
    s=sub(s,'patterns();singles_pairs();','patterns();layout();singles_pairs();')
    s=sub(s,'        stats();','''        stats();
        cout<<"F duo "<<engine<<" "<<slot_cap<<" "<<parlen<<char(10);''')
    s=sub(s,'memset(table,0,sizeof(table));memset(ids,0,sizeof(ids));','')
    Path("duo.cpp").write_text(s)
    t=Path("braid.sh").read_text().replace("braid","duo").replace("v_scalar","j_scalar")
    Path("duo.sh").write_text(t)
if __name__=="__main__":main()
