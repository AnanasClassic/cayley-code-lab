from pathlib import Path
import numpy as np
import scipy.sparse as sp
from scipy.optimize import linprog
import random,time,sys,collections,statistics as st
def data(H,file):
    M=np.array([[int(a)for a in x]for x in Path(H).read_text().splitlines()],dtype=np.int32)
    for line in Path(file).read_text().splitlines():
        if line.startswith("S "):
            a,b,c=line[2:].split('|')
            cap,t,odd,slack,*used=map(int,a.split())
            avail=np.ones(M.shape[1],dtype=bool)
            avail[list(map(int,b.split()))]=False
            packed=np.array(list(map(int,c.split())))
            s=M[:,used].sum(axis=1)%2
            H=M[:,avail]
            assert s.sum()==odd and len(packed)==cap-t-slack and max(H[packed].sum(axis=0))==1 and s[packed].all()
            yield cap,t,H,s,packed
def dual(H,s):
    A=sp.csr_matrix(H,dtype=float)
    O=A[s==1]
    E=A[s==0]
    even,nb=E.nonzero()
    I=sp.csr_matrix((np.full(len(even),2.),(np.arange(len(nb)),nb)),shape=(len(nb),A.shape[1]))
    C=sp.vstack([-O,I-E[even]])
    rhs=np.zeros(C.shape[0])
    rhs[:O.shape[0]]=-1
    v=linprog(np.ones(C.shape[1]),A_ub=C,b_ub=rhs,bounds=(0,None),method='highs-ds')
    return v.fun if v.success else 1.e3
def inspect(fname,limit):
    rng=random.Random(2157)
    by_t=collections.defaultdict(list)
    for cap,t,H,s,P in data('qc/K48.txt',fname):
        if len(by_t[t])>=limit:continue
        d=dual(H,s)
        by_t[t].append((s.sum(),len(P),d,d-len(P),float(d>cap-t+1.e-6)))
    print('depth samples odds pack LP gain reject',flush=True)
    for t,q in sorted(by_t.items()):
        print(t,len(q),*(round(v,2)for v in np.mean(q,axis=0)),flush=True)
if __name__=="__main__":inspect(sys.argv[1],int(sys.argv[2]))
