"""Поиск стационарной точки. Строгая проверка выполняется отдельно."""
from decimal import Decimal as D, localcontext


def entropy(x):
    return -(x*x.ln()+(1-x)*(1-x).ln())/D(2).ln()


def term(z,r):
    B=1+2*z*r+r*r
    w=r*(z+r)/B
    d=2*z*r/B
    inv=r.ln()/(w/(1-w)).ln()
    C=B.ln()/D(2).ln()+2*inv*(1-w).ln()/D(2).ln()
    return w,d,inv,C


def free(z,s,disjoint):
    if disjoint:
        # s is the density of free positions in one side of a pair
        b=(s/(z*(1-2*s))).ln()/(s/(1-s)).ln()
        return s,2*s,b,(2*b*(1-s).ln()-(1-2*s).ln())/D(2).ln()
    return term(z,s)


def system(x,disjoint=False):
    z,s,t,delta=x
    u,d,j,_=free(z,s,disjoint)
    v,e,k,_=term(z,t)
    return [entropy(u)+entropy(v)-1,d+e-2*delta,j-k-D('.25'),entropy(delta)-D('.5')]


def solve(disjoint=False):
    x=list(map(D,['.2821','.000009' if disjoint else '.000032','.98','.110028']))
    h=D('1e-30')
    for _ in range(9):
        y=system(x,disjoint)
        cols=[]
        for j in range(4):
            t=x.copy()
            t[j]+=h
            cols.append([(l-r)/h for l,r in zip(system(t,disjoint),y)])
        rows=[list(row) for row in zip(*cols,y)]
        for i in range(4):
            rows[i]=[a/rows[i][i] for a in rows[i]]
            for j in range(4):
                if i!=j:rows[j]=[a-rows[j][i]*b for a,b in zip(rows[j],rows[i])]
        x=[u-row[-1] for u,row in zip(x,rows)]
    return x


if __name__=='__main__':
    for disjoint in (False,True):
        print("disjoint",disjoint)
        with localcontext() as c:
            c.prec=68
            z,s,t,d=solve(disjoint)
            print('z,s,t,delta',z,s,t,d,sep='\n')
            print('residual',system([z,s,t,d],disjoint))
            u,p,b,C=free(z,s,disjoint)
            v,q,l,K=term(z,t)
            print('u,d1,1/P,logC',u,p,b,C,sep='\n')
            print('v,d2,1/Q,logC',v,q,l,K,sep='\n')
            H=entropy
            a=H(u)/2
            j=D(0) if disjoint else (u-p/2)/2
            G=(1-H(p)-H(q))/2
            g=p/2 if disjoint else (p+(1-p)*H(2*j/(1-p)))/2
            cost=(H(v)-q-(1-q)*H((v-q/2)/(1-q)))/2
            E=G+3*a/2-g+cost
            dual=1-l-(C+K)/2+d*z.ln()/D(2).ln()
            print('free p, cancel j/n, n per 2, a,G,g,cost,E,dual',p/2,j,2/j if j else None,a,G,g,cost,E,dual,sep='\n')
