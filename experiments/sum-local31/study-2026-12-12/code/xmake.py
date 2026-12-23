"""Create isolated, matched exact variants, preserving all older study sources."""
from pathlib import Path
OPTIONS='nostair samebases eclassic eoptimal stdcolex refpb singlecut equalcut samemodel'.split()
def replace(s,a,b):
    assert s.count(a)==1,a
    return s.replace(a,b)
def build():
    code=Path('extend.cpp').read_text()
    names=' || '.join('variant=="'+m+'"' for m in OPTIONS)
    code=replace(code,'bool route=variant=="route"',f'bool extra={names};\n        bool route=extra||variant=="route"')
    code=replace(code,'if(variant=="pathw")how=8;', '''if(variant=="pathw")how=8;
        if(variant=="nostair")how=3;
        if(variant=="stdcolex")how=0;
        if(variant=="refpb")how=7;
        if(variant=="singlecut"||variant=="equalcut")how=5;
        if(variant=="equalcut")uniform=true;''')
    code=replace(code,'if(!usepar&&!uniform', '''if(variant=="samemodel"||variant=="equalcut")usepar=false;
        if(!extra&&!usepar&&!uniform''')
    code=replace(code,'variant=="steady"?3:0','(extra||variant=="steady")?3:0')
    code=replace(code,'if(duplicates>=max(2,n/20)', '''if(variant=="samebases"||variant=="eclassic"||variant=="eoptimal"){
                    solve(mat,variant=="samebases"?"combined":variant=="eclassic"?"classic":"optimal",target,B);
                    continue;
                }
                if(duplicates>=max(2,n/20)''')
    Path('xresolve.cpp').write_text(code)
    py=replace(Path('exstudy.py').read_text(),'import exaudit\n','import exaudit\nfrom xmake import OPTIONS\nexaudit.MODES+=OPTIONS\n')
    Path('xstudy.py').write_text(py)
    sh=Path('exstudy.sh').read_text().replace('extend.cpp','xresolve.cpp').replace('exstudy.py','xstudy.py')
    sh=replace(sh,'VALIDATE=1 "$py" exaudit.py 54',"""VALIDATE=1 "$py" -c 'import xstudy as x;x.exaudit.MODES=x.OPTIONS;x.exaudit.quick(61)'""")
    Path('xstudy.sh').write_text(sh)
if __name__=='__main__':build()
