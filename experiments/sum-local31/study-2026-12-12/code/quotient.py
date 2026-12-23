"""Separate GF(2) elimination for replay of equality cases and lifted words.
One-based input coordinate positions. No row or basis from the native code is used.
"""
from collections import Counter
from functools import reduce
from operator import xor
from coveraudit import rank
def restrict(col,k,win,method):
    n=len(col);W=win['w'];a=win['b']
    W0,k2,ps,pplus,empty,L,*drop=win['contract']
    assert W0==W and len(drop)==L and empty in(0,1)
    d=Counter(i for _,s,e,U in win['sets']for i in U)
    T=[i for i in range(1,n+1)if d[i]<a]if method!='eqonly'else []
    assert T==drop and sum(x[0]for x in win['sets'])==a*W
    eq={};rhs=[]
    def add(x):
        while x:
            bit=x.bit_length()-1
            if bit not in eq:
                eq[bit]=x;break
            x^=eq[bit]
    def residue(x):
        for t in sorted(eq,reverse=True):
            if x>>t&1:x^=eq[t]
        return x
    for i in T:add(col[i-1])
    assert len(eq)==ps
    if method!='eqzero':
        for q,s,e,U in win['sets']:
            x=reduce(xor,(col[i-1]for i in U),0)
            if q%2:rhs.append(x)
            else:add(x)
        tot=reduce(xor,col,0)
        if W%2:rhs.append(tot)
        else:add(tot)
        for v in rhs[1:]:add(v^rhs[0])
    assert len(eq)==ps+pplus and k2==k-ps-pplus
    vert=[residue(x) for x in col]
    assert all(vert[t-1]==0 for t in T) and rank(vert)==k2
    closed=(not k2)or bool(rhs and not residue(rhs[0]))or (W%2==1 and not reduce(xor,vert,0))
    assert bool(empty)==closed
    return vert,k2,set(T),closed
def project(col,k,r,method):
    last=None
    for win in r['windows']:
        kind=win['special']//10
        if kind==0:yield win,col,k
        elif kind==1:
            yield win,col,k
            last=restrict(col,k,win,method)
        else:
            assert kind==2 and last and not last[3]
            yield win,last[0],last[1]
            last=None
