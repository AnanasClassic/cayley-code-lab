from collections import Counter
import json,itertools,sys
def counts(z,E):
    J=len(E);L=len(E[0])
    counts=Counter()
    for b in range(L):
        def step(p,used,cs,t,depth):
            if depth==5:return
            for j in range(J):
                if j==p: continue
                a=(t%z+E[j][t//z])%z
                c=j*z+a
                if c in cs:continue
                for l in range(L):
                    v=z*l+(a-E[j][l])%z
                    if v==t:continue
                    if v==b*z:
                        counts[depth+1]+=1;continue
                    if depth<4 and v not in used:step(j,used+[v],cs+[c],v,depth+1)
        step(-1,[b*z],[],b*z,0)
    print({k:v//(2*k)for k,v in counts.items()})
if __name__=="__main__":
    d=json.load(open('source/kasai.json'))[-1]
    counts(d['P'],d['E'])
