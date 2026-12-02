"""Rebuild parity checks from the published generators or the original MacKay alist."""
import hashlib
import json
from pathlib import Path
from math import gcd
ROOT=Path(__file__).resolve().parent
def rref(rows,n):
    a=rows.copy();piv=[]
    for j in range(n):
        k=len(piv)
        i=next((i for i in range(k,len(a)) if (a[i]>>j)&1),None)
        if i is None:continue
        a[k],a[i]=a[i],a[k]
        for i in range(len(a)):
            if i!=k and a[i]>>j&1:a[i]^=a[k]
        piv.append(j)
    return a[:len(piv)],piv
def dual(rows,n):
    a,piv=rref(rows,n)
    out=[(1<<j)|sum(((x>>j)&1)<<i for x,i in zip(a,piv)) for j in range(n) if j not in piv]
    assert all(not ((h&g).bit_count()%2) for h in out for g in rows)
    return out
def qr(p):
    # Cyclic shifts of the nonzero quadratic-residue incidence vector,
    # together with the all-ones vector, span the odd-like QR code (up to
    # the equivalent choice of quadratic non-residues). Then extend by parity.
    q=sum(1<<j for j in {i*i%p for i in range(1,p)})
    mask=(1<<p)-1
    gen=[mask]+[((q<<i)|(q>>(p-i)))&mask for i in range(p)]
    return [v|((v.bit_count()%2)<<p) for v in gen]
if __name__=="__main__":
    name="QR200"
    rows=dual(qr(199),200)
    matrix="".join(f"{r:0200b}"[::-1]+"\n" for r in rows).encode()
    assert matrix==(ROOT/"matrices/QR200.txt").read_bytes()
    print("Rebuilt the supplied QR200 parity-check matrix.")
