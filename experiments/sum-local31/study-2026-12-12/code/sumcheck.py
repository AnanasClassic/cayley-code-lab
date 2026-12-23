from prefixcheck import *
from sumlaw import component_data,all_prefixes
def test():
    total=count=coupled=0
    rng=random.Random(2432301)
    for m in range(7):
        for L in lattice(m)[0]:
            for W in L:
                R=independent_basis(W);r=m-len(R)
                X=rng.getrandbits(m);H=dual(transpose(R,m));v=X.bit_count()
                for _ in range(3):
                    if len(R)>=2:
                        i,j=rng.sample(range(len(R)),2);R[i]^=R[j]
                q=list(component_data(R,m,X))
                tab=all_prefixes(q);picked=all_prefixes(q,2,True)
                t=rng.randint(0,r)
                assert all_prefixes(q,1,skip=t)==tab[t][:2]
                if len(q)>1:coupled+=1
                work,_=brute(H)
                for k,vec in enumerate(work):
                    exact=[0]*(v+1)
                    for z,val in vec.items():exact[(z&X).bit_count()]+=val
                    assert tab[k]==exact and picked[k]==exact[::-1][:3],(m,W,q,k,tab[k],exact,picked[k])
                    count+=1
                total+=1
    print('direct sums',total,coupled,count)
if __name__=="__main__":test()
