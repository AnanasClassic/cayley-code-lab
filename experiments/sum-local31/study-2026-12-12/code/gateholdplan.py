from covergrid import setup
from mergepanel import fresh
import panels as p
def sizes(i):
    n=[107,121,133,145][i//6]+[1,3,7,9,13,16][i%6]
    rate=[.35,.405,.475,.52,.585,.655][(i%6+5*(i//6))%6]
    return n,round(n*rate)
def freeze():
    a='gatehold'
    A=p.build(a,616073205,p.families+['mixed-rows','swaps','qc-sparse'],24,sizes)
    fresh(a,A);assert len(A)==384
    methods='overFull overPrefix overGate overHist prefixFree prefixFull overlap pair pairFull pairDP pairThree adapt faces steady samebases nostair A-full-5-3-10'.split()
    setup(a,A,6.,3,methods,55250282)
if __name__=="__main__":freeze()
