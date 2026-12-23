"""Independent GF(2)[X] check of the span of all maximal-cofactor words."""
import itertools as it,math,random,json,csv
from pathlib import Path
from cofactors import basis,shifts
def mul(x,y):
    p=0
    while y:
        p^=x<<((y&-y).bit_length()-1)
        y&=y-1
    return p
def mod(x,y):
    if not y:raise ArithmeticError("division by zero")
    while x.bit_length()>=y.bit_length():x^=y<<(x.bit_length()-y.bit_length())
    return x
def gcd(a,b):
    while b:a,b=b,mod(a,b)
    return a
def delta(A,cols):
    v=0
    for perm in it.permutations(cols):
        x=1
        for row,j in zip(A,perm):x=mul(x,row[j])
        v^=x
    return v
def check(A,z):
    J=len(A);L=len(A[0])
    f=(1<<z)|1;g=f
    d={I:mod(delta(A,I),f)for I in it.combinations(range(L),J)}
    for term in d.values():g=gcd(g,term)
    r=(L-J)*(z-(g.bit_length()-1))
    words=[]
    for I in it.combinations(range(L),J+1):
        a=[]
        for j in I:
            v=d[tuple(x for x in I if x!=j)]
            a.extend(j*z+i for i in range(z)if v>>i&1)
        if a:
            for row in A:
                syn=0
                for pos in a:syn^=row[pos//z]<<(pos%z)
                assert not mod(syn,f)
            words.append(tuple(a))
    direct=len(basis(y for w in words for y in shifts(w,z)))
    assert direct==r,(direct,r,A,z)
    return direct,g
def main():
    rows=[]
    for f in ('manifest','extra'):
        for data in json.loads(Path('qc',f+'.json').read_text()):
            name=data['name'];z=data['z'];H=Path('qc',name+'.txt').read_text().splitlines();J=len(H)//z;L=len(H[0])//z
            A=[[sum(1<<s for s in range(z)if H[l*z+s][b*z]=='1')for b in range(L)]for l in range(J)]
            rank,g=check(A,z)
            assert rank<=data['k']
            rows.append(dict(name=name,J=J,L=L,z=z,k=data['k'],rank=rank,codimension=data['k']-rank,degree=g.bit_length()-1,g=hex(g)))
    for f in ('cycles','kasai3'):
        path=Path('tables',f+'-cofactors.csv')
        if path.exists():
            for r in csv.DictReader(path.open()):
                v=next(d for d in rows if d['name']==r['name'])
                assert v['rank']==int(r['rank_cofactor'])
    with Path('tables/algebra.csv').open('w',newline='')as f:
        wr=csv.DictWriter(f,fieldnames=rows[0]);wr.writeheader();wr.writerows(rows)
    rng=random.Random(528794)
    tests=0
    for J in range(1,5):
        for L in range(J+1,J+4):
            for z in range(1,17):
                for _ in range(4):
                    A=[[rng.getrandbits(z) for i in range(L)]for j in range(J)]
                    if _==0:A[-1]=[0]*L
                    if _==1:A=[[mod(mul(3,c),(1<<z)|1)for c in h]for h in A]
                    check(A,z);tests+=1
    print(len(rows),'monomial arrays and',tests,'polynomial matrices verified')
if __name__=="__main__":main()
