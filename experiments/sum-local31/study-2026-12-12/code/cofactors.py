"""Cofactor words over F2[X]/(X^Z-1), their ranks and minimum orbit counts."""
from pathlib import Path
from itertools import combinations,permutations
from collections import Counter
import json,csv,sys
def shifts(word,z):
    return {tuple(sorted(v//z*z+(v+t)%z for v in word))for t in range(z)}
def basis(words):
    b={}
    for w in words:
        x=sum(1<<i for i in w)
        while x:
            t=x.bit_length()-1
            if t not in b:
                b[t]=x;break
            x^=b[t]
    return b
def in_span(x,b):
    while x:
        t=x.bit_length()-1
        if t not in b:return False
        x^=b[t]
    return True
def minors(E,z):
    J=len(E);L=len(E[0])
    for I in combinations(range(L),J+1):
        a=set()
        for b in I:
            for p in permutations(i for i in I if i!=b):
                v=sum(E[j][i]for j,i in enumerate(p))%z
                a.symmetric_difference_update([z*b+v])
        yield I,tuple(sorted(a))
def profile(name,z,w,d,A,k):
    H=Path(f'qc/{name}.txt').read_text().splitlines();J=len(H)//z;L=len(H[0])//z
    E=[[next(t for t in range(z)if H[i*z+t][b*z]=='1')for b in range(L)] for i in range(J)]
    rows=[int(r[::-1],2)for r in H]
    allwords=set();mins=set();profiles=[]
    for I,a in minors(E,z):
        x=sum(1<<i for i in a)
        assert not any((x&h).bit_count()%2 for h in rows)
        profiles.append(len(a))
        if not a:continue
        pos=shifts(a,z);allwords.update(pos)
        if len(a)==d:
            assert min(pos) in w
            mins.add(min(pos))
        assert len(a)>=d
    expanded=set().union(*(shifts(a,z) for a in w))
    assert len(expanded)==A
    am=sum(len(shifts(a,z))for a in mins)
    span=basis(allwords)
    mspan=basis(expanded)
    inside=sum(in_span(sum(1<<i for i in a),span)for a in expanded)
    even=sum(all(v%2==0 for v in Counter(i//z for i in a).values()) for a in expanded)
    covered=len(set().union(*(set(a)for a in expanded)))
    # In a monomial array every block parity is constrained by their total.
    assert len(span)<=k-(L-1) or z%2==0
    return dict(name=name,n=z*L,k=k,d=d,A=A,orbits=len(w),cofactor_orbits=len(mins),A_cofactor=am,A_other=A-am,rank_min=len(mspan),rank_cofactor=len(span),rank_union=len(basis(expanded|allwords)),A_min_in_cofactor_span=inside,A_block_even=even,covered=covered,cofactor_weights=' '.join(map(str,profiles)))
def main(label='cycles'):
    data=[]
    tab=Path('tables')
    orbs=list(csv.DictReader((tab/(label+'-orbits.csv')).open()))
    for r in csv.DictReader((tab/(label+'.csv')).open()):
        h=r['name'];n=int(r['n']);z=next(d['z']for f in ('manifest','extra')for d in json.load(open(f'qc/{f}.json'))if d['name']==h)
        w={tuple(int(a)-1 for a in u['support'].split())for u in orbs if u['name']==h}
        data.append(profile(h,z,w,int(r['d']),int(r['A']),int(r['k'])))
        a=data[-1];print(h,a['orbits'],a['cofactor_orbits'],a['A_other'],a['rank_min'],a['rank_cofactor'],a['A_min_in_cofactor_span'],a['A_block_even'],a['cofactor_weights'][:48])
    with (tab/(label+'-cofactors.csv')).open('w',newline='')as f:
        writer=csv.DictWriter(f,fieldnames=data[0]);writer.writeheader();writer.writerows(data)
if __name__=="__main__":main(*sys.argv[1:])
