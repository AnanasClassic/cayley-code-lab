"""Independent exact check of the binary subcode supported on repeated coordinates.
An audit after the repetition experiment. No assumptions on the construction.
"""
from functools import reduce
from itertools import chain
from pathlib import Path
from statistics import mean
import csv,json,collections,time,hashlib
from coveraudit import gen
def light_relations(c,split=1):
    m=collections.Counter(c)
    return sum((1<<i)for i,u in enumerate(c)if u and m[u]>split)
def restricted(h,mask):
    B={};V=[]
    for row in h:
        v=row&mask
        while v:
            a=v&-v
            if a in B:v^=B[a]
            else:B[a]=v;break
    residual=mask^sum(B)
    for j in sorted(B,reverse=True):assert (B[j]&-B[j])==j
    while residual:
        x=residual&-residual;residual^=x
        for j in sorted(B,reverse=True):
            if (B[j]&x).bit_count()%2:x|=j
        assert x and not x&~mask and all(not (q&x).bit_count()%2 for q in h)
        V.append(x)
    return V
def exact(h,mask,cap=20):
    basis=restricted(h,mask)
    if not basis or len(basis)>cap:return len(basis),0,0
    best=0;z=0;v=0;d=len(h)+mask.bit_count()+1
    for i in range(1,1<<len(basis)):
        v^=basis[(i&-i).bit_length()-1]
        w=v.bit_count()
        if w<d:d=w;z=0;best=v
        if w==d:z+=1
    assert 0<best.bit_count()==d and all(not (r&best).bit_count()%2 for r in h)
    return len(basis),best,z
def visit(name):
    t0=time.monotonic();raw=Path("inputs",name+".txt").read_bytes()
    n,h,g,c=gen(raw)
    mask=light_relations(c)
    d,b,z=exact(h,mask)
    return dict(name=name,n=n,k=len(g),repeat=mask.bit_count(),dimension=d,best=b.bit_count()or None,count=z,
                word=' '.join(str(i+1)for i in range(n)if b>>i&1),elapsed=time.monotonic()-t0)
def main(label='bundlehold'):
    rows=[];data=json.load(open(label+'.json'))
    for q in data:
        a=visit(q['id'])
        rows.append(dict(family=q['family'],**a,inserted=q['params'].get('inserted')))
    p=Path('tables',label+'-companion.csv')
    with p.open('w')as f:
        writer=csv.DictWriter(f,fieldnames=rows[0]);writer.writeheader();writer.writerows(rows)
    print(label,'inputs',len(rows),'dimensions',collections.Counter(v['dimension']for v in rows))
    for fam in sorted({v['family']for v in rows}):
        z=[v for v in rows if v['family']==fam]
        print(fam,len(z),sum(v['dimension']>0 for v in z),sum(v['best']==v['inserted']and v['inserted']is not None for v in z),
              mean([v['best']for v in z if v['best']]or[0]))
    print('Python audit time incl independent G and checking',sum(v['elapsed']for v in rows))
if __name__=='__main__':main()
