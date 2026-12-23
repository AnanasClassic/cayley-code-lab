"""Assemble the independent kernels in one translation unit, with all nested
includes resolved and a common driver. Preserve archived experimental code.
"""
from pathlib import Path
import re,sys
def sub(s,old,new):
    assert s.count(old)==1,old
    return s.replace(old,new)
def main():
    seen=set()
    def read(name):
        if name=='locks.cpp':name='protect.cpp'
        if name in seen:return ''
        seen.add(name)
        s=Path(name).read_text().replace('#pragma once\n','')
        if name=='impulse.cpp':s=s[:s.index('\nint main(')]
        if name=='wide.hpp':
            s=sub(s,'    Code(string file','    Code(const Code& parent,std::nullptr_t) : Code(parent) {}\n    Code(string file')
        if name=='blendmeter.cpp':
            s=sub(s,'k<12||k>512||r<80||r>512','k<12||k>=N||r<80||r>=N')
            s=sub(s,'else dispatch<8>();','else if(r<=512)dispatch<8>();else dispatch<16>();')
        if name in ('protect.cpp','costrecords.cpp'):
            s=sub(s,'rel.discover(h,n,r,small,rounds,seed^518218761ULL);','if(!rel.passes)rel.discover(h,n,r,small,rounds,seed^518218761ULL);')
        if name=='costrecords.cpp':
            s=sub(s,'    void run_c(string desc,U seed){','    void run_c(string desc,U seed,opposite::Protect* bumper=nullptr){')
            s=sub(s,'        freecount=k-int(pick.columns.size());','        if(bumper&&pick.closure)bumper->before(*this,pick,seed,check,end_time);\n        freecount=k-int(pick.columns.size());')
        if name=='tangent.cpp':
            s=sub(s,'    void runenergy(string method,U seed){','    void runenergy(string method,U seed,vector<Bits> guide={}){')
            s=sub(s,'        graph(seed);','        if(!guide.empty())h.swap(guide);\n        graph(seed);')
            s=sub(s,'        rescale();','        if(!guide.empty())h.swap(guide);\n        rescale();')
        if name=='impulse.cpp':
            s=sub(s,'    void execute(string opts){','    void execute(string opts,vector<Bits> guide={}){')
            s=sub(s,'        graph();width=0;', '        if(!guide.empty())h.swap(guide);\n        graph();\n        if(!guide.empty())h.swap(guide);\n        width=0;')
        if name=='localbasis.hpp':
            s=sub(s,'    vector<Bits> row;','    vector<Bits> row,detected;')
            s=sub(s,'for(auto&v:g)if(marked.insert(v))row.push_back(v);','for(auto&v:g){detected.push_back(v);if(marked.insert(v))row.push_back(v);}')
        # Leave system headers standard. Each local header is required once.
        return ('\n// ===== '+name+' =====\n'+re.sub(r'^#include "([^"]+)"\s*$',lambda m:read(m[1]),s,flags=re.M)+'\n')
    src='// Self-contained C++17 implementation. Built with suitegen.py.\n'
    for m in ['UNIFIED','COSTRECORDS','TILES','FOLD']:src+='#define '+m+'_LIBRARY\n'
    src+=''.join(read(f)for f in ('unified.cpp','costrecords.cpp','tiles.cpp','tangent.cpp','impulse.cpp','route.inc'))
    print(len(src),len(seen),*sorted(seen))
    Path('suite.cpp').write_text(src)
if __name__=="__main__":main()
