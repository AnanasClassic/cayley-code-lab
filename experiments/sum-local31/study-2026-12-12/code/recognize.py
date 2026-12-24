"""Find a matching monomial array from H using its row space only.
Coordinates are kept in the supplied order. A known block layout is used
only as a hypothesis and is never trusted without row-space equality.
"""
from pathlib import Path
from itertools import combinations
from time import monotonic
def parse(data):
    lines=[]
    for raw in data.splitlines():
        s=''.join(raw.split('#',1)[0].split())
        if not s:continue
        if set(s)-set('01') or lines and len(s)!=len(lines[0]):raise ValueError('H must be rectangular and binary')
        lines.append(s)
    if not lines:raise ValueError('H is empty')
    return len(lines[0]),[int(v[::-1],2)for v in lines]
def serialize(n,rows):return ''.join(f'{v:0{n}b}'[::-1]+'\n' for v in rows)
def rref(rows):
    # Rightmost set bits in integer arithmetic denote the first H column.
    # Row order is fixed by the pivot positions.
    d={}
    for v in rows:
        while v:
            lead=v&-v
            if lead in d:v^=d[lead]
            else:d[lead]=v;break
    b=sorted(d)
    for i in range(len(b)-1,-1,-1):
        lead=b[i];val=d[lead]
        for j in range(i):
            q=b[j]
            if d[q]&lead:d[q]^=val
    return tuple(d[i]for i in b)
def inside(v,basis):
    for row in basis:
        if v&(row&-row):v^=row
    return not v
def rows_of(E,z):
    return [sum(1<<(i*z+(t-e)%z)for i,e in enumerate(layer)) for layer in E for t in range(z)]
def norm_row(v,z,L):
    mask=(1<<z)-1
    t=[]
    for _ in range(L):
        a=v&mask
        if a.bit_count()!=1:return None
        t.append(a.bit_length()-1)
        v>>=z
    return tuple((t[0]-x)%z for x in t)
def candidates(basis,order,L,z,until):
    seen=set()
    def probe(v):
        if v.bit_count()!=L:return None
        e=norm_row(v,z,L)
        if e is None or e in seen:return None
        seen.add(e)
        return e
    for v in basis:
        if (e:=probe(v)) is not None:yield e
    if order>=2:
        for i,v in enumerate(basis):
            for q in range(i):
                w=v^basis[q]
                if w.bit_count()==L and (e:=probe(w)) is not None:yield e
            if monotonic()>until:raise TimeoutError
    if order>=3:
        for i,v in enumerate(basis):
            for j in range(i):
                a=v^basis[j]
                for q in range(j):
                    w=a^basis[q]
                    if w.bit_count()==L and (e:=probe(w)) is not None:yield e
            if monotonic()>until:raise TimeoutError
def identify(n,rows,basis=None,until=float('inf'),blocks=None,max_attempts=5000):
    """Return one proved presentation, or None without excluding other forms."""
    b=rref(rows)if basis is None else basis
    r=len(b)
    if not r:return None
    work=0
    for L in ([blocks]if blocks else range(2,9)):
        if n%L:continue
        z=n//L
        if not 1<=z<=255 or r<z or r>4*z-3:continue
        if monotonic()>until:raise TimeoutError
        tips=sum(1<<(z*j+z-1)for j in range(L))
        # Verify invariance for a generator before trying any support search.
        if any(not inside(((x&tips)>>(z-1))|((x&~tips)<<1),b)for x in b):continue
        # The average number of pivots per translate is exactly r/Z.
        order=r//z
        seen=[]; seen_set=set()
        def source():
            for v in rows:
                if v.bit_count()==L:
                    e=norm_row(v,z,L)
                    if e is not None:yield e
            yield from candidates(b,order,L,z,until)
        for e in source():
            if e in seen_set:continue
            seen_set.add(e)
            for J in [3,4]:
                if r>J*z-J+1 or (J==4 and (n>1024 or z>128)):continue
                for short in combinations(seen,J-1):
                    work+=1
                    if work>max_attempts or monotonic()>until:raise TimeoutError
                    E=short+(e,);new=rows_of(E,z)
                    if rref(new)==b:
                        return dict(J=J,L=L,z=z,E=E,order=order,rank=r,tries=work,rows=new)
            seen.append(e)
            # If some row groups coincide, duplicate layers can complete an array.
            if len(seen)<=2 and r<=3*z-2:
                E=tuple(seen+[seen[0]]*(3-len(seen)))
                new=rows_of(E,z)
                if rref(new)==b:return dict(J=3,L=L,z=z,E=E,order=order,rank=r,tries=work,rows=new)
    return None
def check_all():
    import csv,json,random
    rng=random.Random(437041)
    measurements=[]
    for name in ('manifest','extra'):
        data=json.loads(Path('qc',name+'.json').read_text())
        for a in data:
            h=a['name'];n,raw=parse(Path(f'qc/{h}.txt').read_text())
            b=rref(raw)
            assert len(b)==n-a['k']
            mixed=list(b)
            for _ in range(10*len(mixed)):
                if len(mixed)==1:break
                u,v=rng.sample(range(len(mixed)),2);mixed[u]^=mixed[v]
            rng.shuffle(mixed)
            cases=dict(raw=raw,canonical=list(b),mixed=mixed+[0,mixed[0]])
            if Path(f'inputs/{h}.txt').exists():cases['published']=parse(Path(f'inputs/{h}.txt').read_text())[1]
            for kind,rows in cases.items():
                t=monotonic();z=identify(n,rows);dt=monotonic()-t
                assert z and rref(z['rows'])==b and rref(rows)==b,(h,kind)
                measurements.append(dict(name=h,representation=kind,n=n,k=a['k'],rank=len(b),order=z['order'],J=z['J'],L=z['L'],z=z['z'],tries=z['tries'],seconds=dt))
            print(h,z['J'],z['L'],z['z'],round(dt,4),flush=True)
    for path in sorted(Path('inputs').glob('blind*.txt')):
        n,rows=parse(path.read_text())
        assert identify(n,rows) is None
    print(len(measurements),'presentations and 90 dense negative controls')
    with open('tables/recognition.csv','w',newline='')as f:
        wr=csv.DictWriter(f,fieldnames=measurements[0]);wr.writeheader();wr.writerows(measurements)
if __name__=="__main__":check_all()
