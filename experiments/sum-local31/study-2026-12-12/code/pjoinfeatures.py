from pathlib import Path
from xmake import replace as sub
def main():
    s=Path("protectstats.py").read_text().split("def audit():")[0]
    s=sub(s,"    if m.startswith('e-')",'''    family=tilt=asked=pushed=filled=passed=missed=trades=0
    code=[];views=[]
    if m.startswith("f-"):
        f=m.split('-')
        family,tilt=map(int,f[7:9])
        tilt-=5
        m='e-'+'-'.join(f[1:7]+f[9:])
    if m.startswith('e-')''')
    s=sub(s,"            V=0;last=1025","""            assert len(allof('pairs'))==len(allof('clip'))
            V=0;last=1025""")
    s=sub(s,"                V+=ct;last=min(last,best)","""                k0,mode0,f0,addr,bits0,threshold,queries,inserts,size,miss,hits0,trace0,swaps0=map(int,allof('pairs')[i])
                assert (k0,mode0,f0)==(i,family,tilt)
                views.append(q0[8]);code.append(str(trace0));trades+=swaps0
                if family&1:
                    L=K//2
                    assert queries==ct*comb(K-L+1,2) and inserts==ct*comb(L+1,2)
                    assert 0<=size<=8*queries and 0<=miss<=queries
                    if family&2:assert hits0==queries
                    else:assert miss==0 and 0<=hits0<=size
                    if ct:
                        assert 0<addr<=14 and bits0==min(rcount-addr,64) and threshold==(u*bits0+32)//64
                    asked+=queries;pushed+=inserts;filled+=size;passed+=hits0;missed+=miss
                else:assert queries==inserts==hits0==0
                V+=ct;last=min(last,best)""")
    s=sub(s,"            assert tests==V*comb((dim if view==3 else K)+1,2)","""            haspairs=not(family&1)or bool(family&8)
            assert tests==8*asked+V*comb((dim if view==3 else K)+1,2)*haspairs
            if not haspairs:assert passed==hits""")
    s=sub(s,"          elapsed=r['wall'],zone=hex(zone)),trace","""          order=family,tilt=tilt,asked=asked,pushed=pushed,filled=filled,passed=passed,missed=missed,trades=trades,
          completed=int(steps==A*D),prefix='/'.join(code),views='/'.join(views),elapsed=r['wall'],zone=hex(zone)),trace""")
    Path("pjoinbase.py").write_text(s)
if __name__=="__main__":main()
