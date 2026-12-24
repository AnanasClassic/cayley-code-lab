"""Generate the boundary engine with precisely the table of the profile engine."""
from pathlib import Path
import tiergen
def make():
    s=tiergen.make()
    return ('// Generated with cutgen.py. Rolling nearest crossing between two closed families.\n'
        +s[s.index('#include <cstdint>'):s.index('struct Plan{')]
        +Path('cutcore.inc').read_text()+'\n'
        +s[s.index('template<int R> void solve('):])
if __name__=='__main__':Path('cutmeet.cpp').write_text(make())
