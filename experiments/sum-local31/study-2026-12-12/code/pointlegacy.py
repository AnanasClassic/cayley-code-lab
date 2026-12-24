"""Extend word width only for residual dimensions over 512."""
from pathlib import Path
from xmake import replace as sub
def build():
    s=Path("locks.cpp").read_text()
    s=sub(s,"pivot<8>(i,j);prep++;","if(r<=512)pivot<8>(i,j);else pivot<16>(i,j);prep++;")
    s=sub(s,"r<80||r>512","r<80||r>1024")
    s=sub(s,"else dispatch_l<8>();","else if(r<=512)dispatch_l<8>();else dispatch_l<16>();")
    v=Path("costrecords.cpp").read_text()
    v=sub(v,'#include "locks.cpp"',s)
    v=sub(v,"r<80||r>512","r<80||r>1024")
    v=sub(v,"else dispatch_c<8>();","else if(r<=512)dispatch_c<8>();else dispatch_c<16>();")
    return v
if __name__=="__main__":Path("pointlegacy.cpp").write_text(build())
