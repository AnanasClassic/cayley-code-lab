"""Exact checks of the two reductions. Uses all matrices, including deficient ranks."""
from itertools import combinations
from fractions import Fraction as F
from math import comb
from random import Random

def check(truth):
    if not truth:
        raise ArithmeticError("reduction mismatch")

def run(n,j):
    r=n//2
    allh=range(1<<(n*r))
    col=range(1<<r)
    pos=range(n)
    xs=list(combinations(pos,j))
    pp=list(combinations(pos,2))
    step=[i*r for i in pos]
    mask=(1<<r)-1
    def syndrome(h,T):
        y=0
        for i in T:y^=(h>>step[i])&mask
        return y
    def alter(h,i,a):
        return (h&~(mask<<step[i]))|(a<<step[i])
    words=[[x for x in xs if syndrome(h,x)==0] for h in allh]
    planted=[(h,x) for h in allh for x in words[h]]
    check(len(planted)==comb(n,j)*(1<<(r*(n-1))))
    def meanp(g):return F(sum(g(h) for h in allh),len(allh))
    def meanq(g):return F(sum(g(h,x) for h,x in planted),len(planted))
    rng=Random(n*44+j)
    for mode in ('exists','asymmetric'):
        if mode=='exists':
            score=[int(bool(a)) for a in words]
            # For a nontrivial predictor, rank positions by counts of occurrences.
            A=[set(sorted(pos,key=lambda i:-sum(i in x for x in ww))[:r]) for ww in words]
        else:
            score=[F(rng.randrange(5),4) for h in allh]
            A=[set(rng.sample(pos,r)) for h in allh]
        alpha=meanq(lambda h,x:score[h])-meanp(lambda h:score[h])
        # Exact expectation of pair selection over all partners and replacements.
        smooth=[[F(sum(score[alter(h,i,a)] for a in col),len(col)) for i in pos] for h in allh]
        def pair_edge(h,x):
            return F(sum(sum(smooth[h])-n*smooth[h][i] for i in x),2*j*(n-1))
        edge=meanq(pair_edge)
        check(edge==F(n-j,2*(n-1))*alpha)
        def dev(h,x):return F(len(A[h].intersection(x)),j)-F(1,2)
        mu=meanq(dev);v=meanq(lambda h,x:dev(h,x)**2)
        single=[sum(i not in A[alter(h,i,a)] for a in col for i in pos) for h in allh]
        def matched(h,i,l):return (i in A[h])==(l in A[h])
        double=[sum(matched(alter(alter(h,i,a),l,b),i,l) for i,l in pp for a in col for b in col) for h in allh]
        def gap(table,den):
            return (meanq(lambda h,x:table[h])-meanp(lambda h:table[h]))/den
        gap1=gap(single,n*len(col))
        gap2=gap(double,len(pp)*len(col)**2)
        check(gap1==F(j,n)*mu)
        check(gap2==F(2*j*j,n*(n-1))*(v-F(n-j,4*j*(n-1))))
        print(n,j,len(allh),len(planted),mode,alpha,edge,gap1,gap2)

if __name__=='__main__':
    print('n j #H #marked_pairs rule gap forward reverse1 reverse2')
    for j in (1,2,3):run(4,j)
    for j in (451,453):
        for q in (.53,.55,.6178941264):
            acc=.5+(q-.5)*4095/(4096-j)
            print("4096",j,'mean_q=%.9f acc=%.9f'%(q,acc))
