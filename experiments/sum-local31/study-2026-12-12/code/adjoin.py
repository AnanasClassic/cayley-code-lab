from xmake import replace as sub
from pathlib import Path
import json
def make():
    s=Path("blockwave.cpp").read_text()
    s=sub(s,"int t=0,b=0,bidx=0,l=0;","int t=0,b=0,bidx=0,l=0,threshold=0;")
    s=sub(s,'return best-1+counting;','return threshold;')
    s=sub(s,'orbits.clear();best=w;','best=w;')
    s=sub(s,'a->solve();','a->threshold=stoi(argv[8]);if(a->threshold<1||a->threshold>a->n||a->counting!=1)throw runtime_error("threshold");a->solve();')
    s=sub(s,"blockwave H rule bonus last count stride reverse seed seconds origin","spectrum H rule bonus last count stride reverse threshold seconds origin")
    Path("spectrum.cpp").write_text(s)
    s=Path('gapcheck.cpp').read_text()
    s=sub(s,'if(w<W){cerr<<"unexpected smaller word "<<w<<"\\n";exit(3);}','if(w<1||w>W)throw logic_error("weight");')
    Path('gapseries.cpp').write_text(s)
    for a in json.load(open("kumar.json")):
        base=Path('inputs',a['id']+'.base').read_text().split()
        d=a['d_reference'];assert int(base[2])==d
        base[2]=str(d+1+(d%2==0))
        Path('inputs',a['id']+'.series').write_text(' '.join(base)+'\n')
if __name__=="__main__":make()
