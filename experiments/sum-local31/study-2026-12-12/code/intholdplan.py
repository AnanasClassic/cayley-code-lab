from covergrid import setup
from mergepanel import fresh
import panels as p
def sizes(i):
    n=[103,116,132,142][i//5]+[1,4,8,11,15][i%5]
    rate=[.36,.44,.505,.56,.64][(i%5+3*(i//5))%5]
    return n,round(n*rate)
def freeze():
    a='inthold'
    A=p.build(a,472150983,p.families+['mixed-rows','swaps','qc-sparse'],20,sizes)
    fresh(a,A);assert len(A)==320
    methods='intArc intPlain intFinal intRaw arc arcPlain arcLoose intMix intNull overFull pair'.split()
    setup(a,A,5.,3,methods,18561283)
    print([(min(x[j]for x in A),max(x[j]for x in A))for j in ('n','k')])
if __name__=="__main__":freeze()
