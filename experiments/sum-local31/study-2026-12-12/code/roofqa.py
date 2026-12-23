from pathlib import Path
from xmake import replace
def build():
    s=Path('edgeaudit.py').read_text()
    s=replace(s,'from edgegen import OPTIONS','from roofgen import MODES as CHOICES, OPTIONS\nfrom imageaudit import verify as orbitproof,decisions')
    s=replace(s,'MODES=OPTIONS+["steady","samebases","nostair","stdcolex"]','MODES=OPTIONS+list(CHOICES)')
    s=replace(s,'choice=[];pin=None','choice=[];pin=None;orbit=None')
    s=replace(s,"        if c=='X':", """        if c=='O':
            assert orbit is None
            orbit=list(map(int,p))
        elif c=='I':
            extra[-1]['image']=[*map(int,p[:-1]),float(p[-1])]
        elif c=='D':
            z=extra[-1]
            z.setdefault('decision',{})[str(len(z['steps']))]=list(map(int,p))
        elif c=='X':""")
    s=replace(s,"sequence.append('J')","""sequence.append('J')
            if orbit is not None:
                assert int(special)==4
                extra[-1]['orbit']=orbit
                orbit=None""")
    s=replace(s,'assert 0<=kind<=2 and 0<=sub<=3',"""assert 0<=kind<=2 and 0<=sub<=4
        period=1
        if sub==4:
            assert not kind
            period,img=orbitproof(info,v)
        else:assert 'orbit'not in v and 'image'not in v""")
    s=replace(s,"if kind!=1:assert sum(z[0]for z in v['sets'])>b*v['w']", """if sub==4:assert period>1
        elif kind!=1:assert sum(z[0]for z in v['sets'])>b*v['w']""")
    s=replace(s,"for j,t,mode,p,B,skipped,build,look,comp,match,tests,peak,cert,lower,timer in v['steps']:","""for idx,(j,t,mode,p,B,skipped,build,look,comp,match,tests,peak,cert,lower,timer) in enumerate(v['steps']):""")
    s=replace(s,"assert counts(m,t,mode,p,B)==(build,look,peak),(m,t,mode,p,B,(build,look,peak),counts(m,t,mode,p,B))","""expected=counts(m,t,mode,p,B)if mode!=9 else decisions(m,t,mode,p,B,v,idx)
                assert expected==(build,look,peak),(m,t,mode,p,B,(build,look,peak),expected)""")
    s=replace(s,'value=(cert+b-1)//b','value=(cert*period+b-1)//b')
    s=replace(s,"        if 'close'in v:", """        if 'image'in v:
            assert sub==4 and img is not None and levels==[q for q,*_ in v['sets']]
            setbound(v['w']+1,*v['image'][-2:])
        if 'close'in v:""")
    Path('roofaudit.py').write_text(s)
    runner=Path('edgerun.py').read_text().replace('import edgeaudit as exaudit','import roofaudit as exaudit').replace('from edgegen import OPTIONS','from roofgen import OPTIONS')
    Path('roofrun.py').write_text(runner)
    mac=Path('edgemac.py').read_text().replace('if mode in (0,3,4,5):','if mode in (0,3,4,5,9):').replace('methods[4]+methods[5]','methods[4]+methods[5]+methods[9]')
    Path('roofmac.py').write_text(mac)
    batch=Path('edge.sh').read_text().replace('dst=build/edge-', 'dst=build/roof-').replace('edge.cpp','roof.cpp').replace('edgeaudit','roofaudit').replace('edgerun','roofrun')
    batch=batch.replace('projected.hpp pmodel.hpp edgeframe.hpp','projected.hpp roofprice.hpp roofframe.hpp mergecost.hpp tariff.inc sweep.hpp pairselect.hpp orbit.hpp imageaudit.py')
    batch=batch.replace('x.MODES=x.OPTIONS;x.quick(40)','x.MODES=["adapt","orbfull","oldprice","orbrequired"];x.quick(30)')
    Path('roof.sh').write_text(batch)
if __name__=='__main__':build()
