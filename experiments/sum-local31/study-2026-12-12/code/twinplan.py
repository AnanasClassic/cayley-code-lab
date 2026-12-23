from covergrid import setup
from mergepanel import fresh
import panels as p
from pathlib import Path
import json,random
def shape(i):
    n=[97,111,125,137][i//6]+[1,3,7,9,13,16][i%6]
    rate=[.35,.42,.49,.535,.615,.674][(i%6+3*(i//6))%6]
    return n,round(n*rate)
def broad():
    a='twinhold'
    A=p.build(a,172911437,p.families+['mixed-rows','swaps','qc-sparse'],24,shape)
    fresh(a,A)
    methods='pair pairThree pairOne pairDP pairEq pairnull orbdual orbbasic adapt faces linear eqadapt steady samebases nostair A-full-5-3-10'.split()
    setup(a,A,6.,3,methods,904112330)
def extra():
    lab='orbitrep'
    A=[]
    for group,f in enumerate(['circ-two','qc-few','qc-many','qc-different']):
        for i in range(30):
            seed=572803285+group*1000+i
            n=[111,121,127,133,138,143,147,150,152,156][i%10]+(i//10-1)
            j,l=[[(1,2)],[(1,3),(2,4),(2,5)],[(3,5),(3,6),(4,7),(3,7),(4,8)],[(2,5),(2,4),(3,5),(3,6),(4,7)]][group][i%[1,3,5,5][group]]
            z=round(n/l);n=l*z
            rng=random.Random(seed)
            h=p.circulant(rng,j,l,z)
            if group==3:
                # A non-systematic random parity check with the same verified shift.
                h=[]
                for b in range(j):
                    patterns=[rng.getrandbits(z)for _ in range(l)]
                    h.extend(sum(p.rotate(v,z,t)<<(u*z)for u,v in enumerate(patterns))for t in range(z))
            # Every instance receives row additions, a row permutation and
            # independent circular rotations of coordinate blocks.
            g=[rng.randrange(z)for _ in range(l)];MASK=(1<<z)-1
            h=[sum(p.rotate((x>>(u*z))&MASK,z,g[u])<<(u*z)for u in range(l))for x in h]
            for t in range(12*len(h)):
                u,v=rng.sample(range(len(h)),2);h[u]^=h[v]
            rng.shuffle(h)
            raw=p.rawtext(n,h);n,r,key=p.canonical(raw)
            name=f'{lab}{group:02d}{i:03d}';file=Path('inputs',name+'.txt')
            if file.exists():assert file.read_bytes()==raw
            file.write_bytes(raw)
            assert n-r<=128 and n-r>0
            A.append(dict(id=name,n=n,k=n-r,r=r,w=-1,family=f,seed=seed,params=dict(j=j,l=l,z=z),sha=p.digest(raw),rref=key))
    fresh(lab,A)
    Path(lab+'.json').write_text(json.dumps(A,indent=2)+'\n')
    methods='pair pairnull orbdual orbbasic adapt pairThree pairOne'.split()
    setup(lab,A,8.,3,methods,1844112033)
    print('ranges',min(x['n']for x in A),max(x['n']for x in A),min(x['k']for x in A),max(x['k']for x in A))
if __name__=='__main__':broad();extra()
