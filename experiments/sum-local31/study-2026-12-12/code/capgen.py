"""Add subtree skipping for repeated passes without changing the order of the masks."""
from pathlib import Path
import tiergen
def make():
    s=tiergen.make()
    def sub(a,b):
        nonlocal s
        assert s.count(a)==1
        s=s.replace(a,b)
    sub('inline bool section(int idx,K z){',"""inline bool fastforward(int idx,int start,int d){
        if(!skip)return false;
        U ways=types[idx].ways[start][d];
        for(int i=idx+1;i<T;i++)ways=mul(ways,types[i].ways[0][current->demand[i]]);
        if(ways>skip)return false;
        visits+=ways;skip-=ways;return true;
    }
    inline bool section(int idx,K z){""")
    sub('const auto&t=types[idx];\n        if(d==1){',
        'const auto&t=types[idx];\n        if(skip&&fastforward(idx,start,d))return false;\n        if(d==1){')
    sub('if(skip){--skip;return false;}','if(skip){--skip;--emitted;return false;}')
    return s
if __name__=='__main__':Path('capmeet.cpp').write_text(make())
