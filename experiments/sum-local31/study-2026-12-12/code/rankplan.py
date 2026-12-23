from covergrid import setup
from mergepanel import fresh
import panels as p
from rankgen import MODES
def shape(i):
    n=[103,120,137][i//7]+[1,3,7,9,10,14,16][i%7]
    rate=[.35,.405,.46,.51,.55,.615,.674][(i%7+3*(i//7))%7]
    return n,round(n*rate)
def main():
    a='rankhold'
    A=p.build(a,712873818,p.families+['mixed-rows','swaps','qc-sparse'],21,shape)
    fresh(a,A)
    methods=MODES+'pair pairThree overlap overlapraw concert'.split()
    setup(a,A,6.,3,methods,256820159)
if __name__=='__main__':main()
