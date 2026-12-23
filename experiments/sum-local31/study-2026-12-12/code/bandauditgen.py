from pathlib import Path
from xmake import replace
def main():
    s=Path("twinaudit.py").read_text()
    s=replace(s,"MODES=OPTIONS+list(CHOICES)+PAIR","from bandgen import MODES as BAND\nfrom bandverify import pathproof, check\nMODES=OPTIONS+list(CHOICES)+PAIR+BAND")
    s=replace(s,"pin=None;orbit=None;comparison=[]","pin=None;orbit=None;comparison=[];ballot=None;extra_paths=[]")
    s=replace(s,"        if c=='B':","""        if c=='BA':ballot=list(map(int,p))
        elif c=='BP':extra_paths.append([int(p[0]),float(p[1]),int(p[2])])
        elif c=='BH':
            v=extra[-1];v.setdefault('band',{})[str(len(v['steps']))]=[*map(int,p[:3]),float(p[3]),*map(int,p[4:])]
        elif c=='B':""")
    s=replace(s,"            if orbit is not None:","""            if ballot is not None:
                assert int(special)==5
                extra[-1]['ballot']=ballot;ballot=None
            if orbit is not None:""")
    s=replace(s,"choice=choice,comparison=comparison","choice=choice,comparison=comparison,extra_paths=extra_paths")
    s=s.replace("sub<=4","sub<=5")
    s=replace(s,"        if sub==4:\n            assert not kind","""        if sub==5:
            assert not kind
            period=pathproof(info,v)
        elif sub==4:
            assert not kind""")
    s=replace(s,"        if sub==4:assert period>1","        if sub in (4,5):assert period>1")
    s=replace(s,"                expected=counts(m,t,mode,p,B)if mode!=9 else decisions(m,t,mode,p,B,v,idx)","""                if mode==10:expected=check(v,levels,j,t,idx,p,n)
                else:expected=counts(m,t,mode,p,B)if mode!=9 else decisions(m,t,mode,p,B,v,idx)""")
    s=replace(s,"            if kind==2:value=",'''            if sub==5 or (sub<4 and method in ("overlap","overlapall","overlapraw","bandall","concert")):value=min(v["w"]+1,value)
            if kind==2:value=''')
    Path('bandaudit.py').write_text(s)
    r=Path('twinmac.py').read_text()
    r=replace(r,'                            if mode in (0,3,4,5,9):',"""                            if mode==10:
                                assert match<=S[t]
                            elif mode in (0,3,4,5,9):""")
    r=replace(r,'multiplicity_bounds=methods[1]+methods[2]','multiplicity_bounds=methods[1]+methods[2],subset_bounds=methods[10]')
    Path('bandmac.py').write_text(r)
if __name__=='__main__':main()
