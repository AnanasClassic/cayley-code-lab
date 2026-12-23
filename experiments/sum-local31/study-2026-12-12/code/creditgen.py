from pathlib import Path
from xmake import replace as sub
def main():
    q=Path('blockwave.cpp').read_text()
    assert q.count('(rankbonus?2*b:0)')==2
    q=q.replace('(rankbonus?2*b:0)','(rankbonus==3?b+(b&1):rankbonus*b)').replace('rankbonus>1','rankbonus>3')
    Path('credit.cpp').write_text(q)
    r=Path('blockcheck.py').read_text()
    r=sub(r,'l*t+2*j*bonus','l*t+(j+j%2 if bonus==3 else j*bonus)')
    r=sub(r,'[(0,0,3,1,1,0),(1,0,2,1,m-1,1),(2,0,3,1,1,0),(2,1,3,1,1,0),(2,1,2,1,m-1,1),(2,1,1,0,1,0)]',
           '[(2,v,3,cnt,1 if cnt else m-1,v%2)for v in range(4)for cnt in range(2)]')
    r=sub(r,'(2,1,3,1,1,0),(d,None)','(2,2,3,1,1,0),(d,None)')
    Path('creditcheck.py').write_text(r)
    p=Path('cisplan.py').read_text().replace('74102911','59329271').replace('cisgrid','credit')
    p=p[:p.index('    s=Path("blockrun.py")')]+'''    from creditrun import plan
    plan("credit")
if __name__=="__main__":main()
'''
    Path("cisnext.py").write_text(p)
    s=Path("cisrun.py").read_text().replace("blockcheck","creditcheck").replace("63184155","2681165")
    s=s[:s.index('            methods=')]+'''            methods=[(tag+str(i),2,i,3,cnt) for tag,cnt in [('proof',0),('count',1),('scalar',0)]
                     for i in ([0,1,3,2]if tag!='scalar'else [3,2])]
'''+s[s.index('            rng.shuffle(methods)'):]
    Path("creditrun.py").write_text(s)
    Path("credit.sh").write_text(Path("blockrun.sh").read_text().replace("blockrun","creditrun").replace("blockwave","credit").replace("blockcheck","creditcheck"))
    Path("creditlog.py").write_text(Path("blockstats.py").read_text().replace('blockcheck','creditcheck'))
    rs=Path('cisstats.py').read_text().replace('cisgrid','credit').replace('blockstats','creditlog').replace('4320','4800')
    rs=rs[:rs.index('    pairs=')]+'''    pairs=[('proof2','proof1'),('proof2','proof3'),('count2','count1'),('count2','count3'),
           ('proof2','proof0'),('count2','count0'),('scalar2','scalar3'),('proof3','proof1'),('count3','count1')]
'''+rs[rs.index('    primary='):]
    rs=sub(rs,"        diff=(a-b)","""        both=(x==1)&(y==1)
        assert np.all(aw[both]<=bw[both]),(tag,other)
        if other.endswith('3') and tag.endswith('2'):
            for z,h in enumerate(H):
                if F[z]=='cis2':assert np.all(aw[z,both[z]]==bw[z,both[z]])
        diff=(a-b)""")
    Path('creditstats.py').write_text(rs)
if __name__=="__main__":main()
