"""Longer, H-only certificates selected for cases with no prior certificate."""
from pathlib import Path
import flatdistance as f,manypass,packholdplan as pl
import tiermeet as t
import json,csv,sys
def example(c,exe,sec):
    n,A,_=pl.make(c)
    H=[list(f.ones(z))for z in A]
    G,k,_=f.generator(n,H)
    groups,u=manypass.discover(G,P=8,rounds=8,seed=8917)
    z=t.solve(n,H,policy='shared',colors=(2,1),nodes=500,maximum=24,provided=groups,seconds=sec,power=23,exe=exe)
    S={x-1 for x in z['support']}
    assert len(S)==z['weight']and S and all(not sum(i in S for i in row)%2 for row in H)
    return z,u
def run(exe,out,sec=0):
    cases={v['id']:v for v in json.load(open('packhold.json'))}
    todo=[r for r in csv.DictReader(open('tables/packhold-bounds.csv'))if r['exact']=='0']
    rows=[]
    for m in todo:
        n=m['name'];c=cases[n]
        r,counts=example(c,exe,float(sec))
        assert r['lower']<=int(m['upper'])and int(m['lower'])<=r['weight']
        print(n,*[r[k]for k in ('lower','weight','groups','stop','queries','peak','passes')],flush=True)
        a=dict(name=n,**{k:r[k]for k in ('n','k','lower','weight','groups','additional','queries','emitted','peak','passes','stop','row_bound','residual')},
             counts=' '.join(map(str,counts)),support=' '.join(map(str,r['support'])))
        rows.append(a)
        with open(out,'w',newline='')as f0:
            w=csv.DictWriter(f0,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
if __name__=='__main__':run(*sys.argv[1:])
