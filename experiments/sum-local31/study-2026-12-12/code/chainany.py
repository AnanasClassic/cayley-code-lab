from functools import lru_cache
from chaintry import peel,transpose
from itertools import combinations, combinations_with_replacement
@lru_cache(None)
def anyorder(a,C):
    if not a:return 0
    if min(len(a),a[0])<=C:return len(a)+a[0]
    def side(x):
        # A step charging for its most costly neighborhood may take C rows
        # and if rows nonconsecutive always use the C largest among eligible.
        return min(min(C,len(x)-i)+x[i]+anyorder(x[:i]+x[i+C:],C)
              for i in range(len(x)) if not i or x[i]!=x[i-1])
    return min(side(a),side(transpose(a)))
def test(B):
    import chainprice
    total=0
    for m in range(1,B+1):
        for a in combinations_with_replacement(range(1,B+1),m):
            for C in range(1,min(m,a[-1])):
                x=a[::-1];p=chainprice.design([(1,u)for u in x],C)[0]
                z=anyorder(x,C)
                if z!=p:print('gap',x,C,p,z);return
                total+=1
        print(m,total,flush=True)
if __name__=='__main__':test(9)
