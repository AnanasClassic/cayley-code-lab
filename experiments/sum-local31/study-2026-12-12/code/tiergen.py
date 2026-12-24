"""Build the threshold-search engine with the same record enumerator as the one-table engine."""
from pathlib import Path
def make():
    s=Path('packmeet.cpp').read_text()
    first=s[:s.index('    inline bool consume(K z)')]
    first=first.replace('if(limit==0)limit=(1ull<<32)-1;','if(limit==0)limit=inf;')
    return ('// Generated with tiergen.py. One decision threshold at a time.\n'
        + first+Path('tiercore.inc').read_text()+
        s[s.index('    inline bool section('):s.index('    void run(){')]
        +Path('tierrun.inc').read_text()+s[s.index('};\ntemplate<int R> void solve('):])
if __name__=='__main__':Path('tiermeet.cpp').write_text(make())
