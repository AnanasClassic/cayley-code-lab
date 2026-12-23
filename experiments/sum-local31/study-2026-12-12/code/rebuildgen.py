from pathlib import Path
from xmake import replace as sub
def build(s):
    pure='namespace coverage {'+Path('uniform.hpp').read_text().split('namespace coverage {')[1]
    s=sub(s,'struct Relations {',pure+'\nstruct Relations {')
    s=sub(s,'        if(!maxDegree)return;\n        HigherChecks','        if(!maxDegree)return;\n        if(high>=32){collect(h,n,r,maxDegree,count,seed);return;}\n        HigherChecks')
    s=sub(s,'\n};\n// Generator columns in current information coordinates.', '\n'+Path('rebuild.inc').read_text()+'\n};\n// Generator columns in current information coordinates.')
    s=sub(s,'flags>=8192','flags>=20480')
    s=sub(s,'            rel.high=plan.flags>>8;','''            rel.high=plan.flags>>8;
            rel.expiry=now()+max(.002,(limit-elapsed())*.30);''')
    s=sub(s,'            passes=rel.passes;nchecks=rel.detected.size();localrank=rel.row.size();','''            cout<<"F recover "<<rel.pre_rank<<" "<<rel.pre_count<<" "<<rel.final_rank<<" "<<rel.projection_passes<<" "<<rel.done<<" "<<rel.projected<<" "<<rel.examined0<<" "<<rel.hits0<<char(10);
            passes=rel.passes;nchecks=rel.detected.size();localrank=rel.row.size();''')
    return s
if __name__=="__main__":
    Path('rebuild.cpp').write_text(build(Path('adds.cpp').read_text()))
    for f in ('adds.sh','addsrun.py'):
        Path(f.replace('adds','rebuild')).write_text(Path(f).read_text().replace('adds','rebuild').replace('from rebuildcheck','from addscheck'))
