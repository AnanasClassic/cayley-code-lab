from pathlib import Path
from xmake import replace
def gen():
    s=Path('exaudit.py').read_text()
    x=s.index("MODES='")
    y=s.index('def parse(text):')
    s=s[:x]+'from edgegen import OPTIONS\nfrom quotient import restrict\nMODES=OPTIONS+["steady","samebases","nostair","stdcolex"]\n'+s[y:]
    s=replace(s,'standard=[];extra=[];sequence=[];choice=[]','standard=[];extra=[];sequence=[];choice=[];pin=None')
    s=replace(s,"if c=='J':","""if c=='X':
            assert pin is None
            pin=list(map(int,p))
        elif c=='K':
            assert extra[-1]['special']//10==1
            extra[-1]['close']=[int(p[0]),float(p[1])]
        elif c=='J':""")
    s=replace(s,"sequence.append('J')","""sequence.append('J')
            if pin is not None:
                assert int(special)//10==1
                extra[-1]['contract']=pin
                pin=None""")
    s=replace(s,"for typ in r['seq']:",'''pending=None
    for typ in r['seq']:''')
    s=replace(s,'assert 0<=e<=a==v[\'size\'] and b>0', '''assert 0<=e<=a==v['size'] and b>0
        kind,sub=divmod(v['special'],10)
        assert 0<=kind<=2 and 0<=sub<=3
        if kind==2:
            assert pending and not pending[3] and lb>=v['w'] and pending[4]==v['w']
            ccol,kk,blocked=pending[:3]
            pending=None
        else:
            ccol,kk,blocked=col,k,set()''')
    s=replace(s,'assert rank(col[j-1]for j in u)==s and k-s<=12', '''assert not (set(u)&blocked)
            assert rank(ccol[j-1]for j in u)==s and kk-s<=12''')
    s=replace(s,'operator.xor,(col[j-1]for j in u)','operator.xor,(ccol[j-1]for j in u)')
    s=replace(s,"assert sum(z[0]for z in v['sets'])>b*v['w']",'''if kind!=1:assert sum(z[0]for z in v['sets'])>b*v['w']
        else:pending=(*restrict(col,k,v,method),v['w'])''')
    s=s.replace("if v['special']==1:","if sub==1:").replace("if v['special']==2:assert a==2 and b==1 and even and len(load)==n","if sub==2:assert a==2 and b==1 and len(load)==n-len(blocked) and not functools.reduce(operator.xor,ccol,0)")
    s=replace(s,'tests==match*(1<<(k-s))','tests==match*(1<<(kk-s))')
    s=replace(s,'if levels[j]>m:value=n+1\n            setbound(value,lower,timer)',"""if levels[j]>m:value=n+1
            if kind==2:value=(v['w']+1 if value>v['w'] else lb)
            setbound(value,lower,timer)
        if 'close'in v:
            assert kind==1 and pending[3] and lb>=v['w']
            setbound(v['w']+1,*v['close'])
            pending=None""")
    Path('edgeaudit.py').write_text(s)
    py=Path('xstudy.py').read_text()
    py=replace(py,'import exaudit\nfrom xmake import OPTIONS\nexaudit.MODES+=OPTIONS','import edgeaudit as exaudit\nfrom edgegen import OPTIONS')
    Path('edgerun.py').write_text(py)
    mac=Path('maccheck.py').read_text()
    mac=replace(mac,"for win in r.get('windows',[]):","""from quotient import project
                    for win,V,K in project(v,len(g),r,method):""")
    mac=replace(mac,'tuple(sorted(v[x-1]for x in u))','tuple(sorted(V[x-1]for x in u))')
    mac=replace(mac,'len(g)-sets[j][1]','K-sets[j][1]')
    Path('edgemac.py').write_text(mac)
    sh=Path('xstudy.sh').read_text().replace('xresolve.cpp','edge.cpp').replace('xstudy.py','edgerun.py').replace('extend-$SLURM','edge-$SLURM')
    sh=replace(sh,"import xstudy as x;x.exaudit.MODES=x.OPTIONS;x.exaudit.quick(61)","import edgeaudit as x;x.MODES=x.OPTIONS;x.quick(40)")
    sh=replace(sh,'pdesign.hpp edgerun.py exaudit.py','edgeframe.hpp edgeplan.hpp edgerun.py edgeaudit.py quotient.py')
    Path('edge.sh').write_text(sh)
if __name__=='__main__':gen()
