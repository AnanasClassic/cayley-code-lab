from pathlib import Path
from xmake import replace as sub
from gategen import modes,weaves
def gen():
    s=Path("circaudit.py").read_text()
    s=sub(s,'def parse(text):','''import gateverify
MODES+=METH
def parse(text):'''.replace('METH',repr(modes)))
    s=sub(s,"if c=='BA':ballot", """if c=='GA':
            v=extra[-1];v.setdefault('pins',{})[str(len(v['steps']))]=list(map(int,p))
        elif c=='BA':ballot""")
    s=sub(s,"levels=[0]*a","levels=[0]*a\n        restricted=False")
    s=sub(s,"if mode==10:expected=check", """expected_rows=gateverify.derive(v,levels,j,lb,ccol,kk,even,method)
                assert v.get('pins',{}).get(str(idx),[0])==[len(expected_rows)]+[b for r in expected_rows for b in r[:2]]
                if expected_rows:restricted=True
                if mode==10:expected=check""")
    s=sub(s,'if sub==5 or (sub<4 and method in ("overlap","overlapall","overlapraw","bandall","concert")):',f'if restricted or sub==5 or (sub<4 and method in {weaves!r}):')
    Path("gateaudit.py").write_text(s)
if __name__=="__main__":gen()
