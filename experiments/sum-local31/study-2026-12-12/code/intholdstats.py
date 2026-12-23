from bandstats import *
import integeraudit,integerverify,gatemac,integerstats,arcstats
from gateholdstats import primary
def main():
    label='inthold'
    rows=verify(label,integeraudit,gatemac)
    assert len(rows)==10560
    P=[('intArc',a)for a in ('intPlain','intFinal','intRaw')]+[('arc','arcPlain'),('intArc','arc'),('intArc','overFull'),('intMix','overFull')]
    pairs=P+[('arc','arcLoose'),('arc','overFull'),('intMix','intNull'),('intNull','overFull'),('overFull','pair'),('intArc','pair'),('arc','pair')]
    contrast(label,rows,pairs);primary(label,P)
    for app,root in ((integerstats,'intArc'),(arcstats,'arc')):
        app.write=lambda path,rows:write(path.replace(label,label+'-'+root),rows)
        stats=app.diagnostic(label,rows,[(a,b)for a,b in pairs if a==root or a=='intMix' and root=='intArc'])
        for t in sorted(set(x["method"]for x in stats)):
            s=[x for x in stats if x["method"]==t]
            print(root,t,'used',sum(x['arc']for x in s),'memory',sum(x['memory_fallback']for x in s),'wall',round(st.mean(x['time']for x in s),5),'proven',sum(x['finished']for x in s))
if __name__=="__main__":main()
