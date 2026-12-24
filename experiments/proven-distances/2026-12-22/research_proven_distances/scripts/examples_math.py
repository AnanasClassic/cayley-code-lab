"""Finite checks for the counterexamples in theory/constructions.md. No project code needed."""
from itertools import product
import json,pathlib

def weights(ws,*tails):
 return [sum(w*a for w,a in zip(ws,v))+sum(sum(c*x for c,x in zip(col,v))%2 for t in tails for col in zip(*t))for v in product((0,1),repeat=len(ws)) if any(v)]
A=[(0,1,1),(1,0,0),(0,0,0)];Z=(0,0,0)
x=weights([1,4,7],A);xx=weights([1,4,4,7],[A[0],Z,A[1],Z],[A[0],A[1],Z,Z]);mp=[(u^v).bit_count()+v.bit_count()for u,v in product([0,7],[0,6])if u|v];cat=[i+j for i,j in [(1,2),(2,3),(3,1)]];c=[j for j in range(512)if all((j&(73<<k)).bit_count()%2==0 for k in range(3))];y=[x for x in c if not x&(73|146)]
assert (min(x),min(xx),min(mp),min(cat))==(3,5,3,3) and len(c)==64 and len(y)==4 and min(v.bit_count() for v in y if v)==2
out={'X_nonzero':x,'XX_nonzero':xx,'matrix_nonzero':mp,'concatenation':cat,'Y1_survivors':y,'Y1_k':2}
(pathlib.Path(__file__).resolve().parents[1]/'verification/counterexamples.json').write_text(json.dumps(out,indent=2)+'\n');print(out)
