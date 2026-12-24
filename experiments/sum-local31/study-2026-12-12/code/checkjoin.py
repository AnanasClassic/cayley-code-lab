from pathlib import Path
from xmake import replace as sub
def assemble(s):
    s=sub(s,'struct Relations {',Path('checkjoin.inc').read_text()+'\nstruct Relations {')
    s=sub(s,'    vector<Bits> row,detected;', '''    vector<Bits> row,detected;
    int high=0;
    long long joined=0,probes=0,truncated=0,visited=0;
    int extended=0;''')
    s=sub(s,'        RowSpan marked(n);','''        joined=extra.joined;probes=extra.probes;truncated=extra.truncated;visited=extra.visited;extended=extra.passes;
        RowSpan marked(n);''')
    s=sub(s,'        Reveal rec(h,n,seed);','''        HigherChecks extra(high,seed);
        Reveal rec(h,n,seed);''')
    s=sub(s,'            ++passes;\n            if(it==3){','''            if(high){
                if(n<=256)extra.scan<4>(rec,a,maxDegree,order);
                else if(n<=512)extra.scan<8>(rec,a,maxDegree,order);
                else extra.scan<16>(rec,a,maxDegree,order);
            }
            ++passes;
            if(it==3){''')
    s=sub(s,'flags>=256','flags>=8192')
    s=sub(s,'            rel.discover(h,n,r,plan.small,plan.depth,seed^518218761ULL);','''            rel.high=plan.flags>>8;
            rel.discover(h,n,r,plan.small,plan.depth,seed^518218761ULL);
            cout<<"F extra "<<rel.high<<" "<<rel.extended<<" "<<rel.probes<<" "<<rel.visited<<" "<<rel.truncated<<" "<<rel.joined<<char(10);''')
    return s
if __name__=="__main__":
    s=assemble(Path('suite.cpp').read_text())
    Path('adds.cpp').write_text(s)
