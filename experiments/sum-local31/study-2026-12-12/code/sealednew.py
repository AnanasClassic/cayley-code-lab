"""Different construction recipes, no optimization on measured weights."""
import random
import panels as p
from devbank import bank,make,admit,freeze
from pathlib import Path
FAMILIAR=['dense','bernoulli','planted','even','self-dual','circulant','qc-dense','permutations','irregular','BCH-short',
          'RM-punctured','direct-sum','repeated','mixed-rows','swaps','qc-sparse','long-dense','small-rate','large-rate',
          'field-image','sparse-dense','high-degree','coupled','product','parity4','H7','H8','two-triangles',
          'mixed-ranks','mixed-shapes','unequal-H7','unequal-forms']
NEW=['RS-image','polar-subset','plotkin','interleaved-RA','serial-accumulators','shared-data',
     'linked-sums','bicycle-two-axis','lift-dihedral','Tanner-15x15','Tanner-7x15','product-checks',
     'inner-simplex','inner-RM16','inner-BCH15','cycle-intersection']
def outer(rng,b,inner,k):
    t=len(inner);width=max(x.bit_length()for x in inner)
    G=p.check_from_gen(t*b,p.random_rows(t*b,k,rng))
    enc=[0]
    for v in inner:enc.extend([u^v for u in enc])
    assert len(set(enc))==len(enc)==1<<t
    A=[sum(enc[(u>>(j*t))&((1<<t)-1)]<<(j*width)for j in range(b))for u in G]
    n=width*b;assert p.rank(A)==k
    return n,p.check_from_gen(n,A)
def reed_solomon(rng,l,k):
    basis=p.alpha(8);indices=rng.sample(range(255),l)
    g=[sum(basis[(j*t+c)%255]<<(8*i) for i,t in enumerate(indices))for j in range(k)for c in range(8)]
    assert p.rank(g)==8*k
    return 8*l,p.check_from_gen(8*l,g)
def hamming_positions(rng,n,m):
    a=rng.sample(range(n),n);d=(1<<m)-1
    assert n%d==0
    return [sum(1<<a[t+j-1]for j in range(1,d+1) if j>>v&1)for t in range(0,n,d)for v in range(m)]
def outer_checks(rng):
    a=rng.randrange(16,26);b=rng.randrange(19,31)
    u=round(a*rng.uniform(.31,.52));v=round(b*rng.uniform(.27,.53))
    A=p.random_rows(a,a-u,rng);B=p.random_rows(b,b-v,rng)
    H=[]
    for i,x in enumerate(A):
        for j in range(b):
            H.append(sum(1<<(s*b+j) for s in range(a)if x>>s&1) | sum(1<<(a*b+i*v+t)for t,y in enumerate(B)if y>>j&1))
    for j,y in enumerate(B):
        for i in range(a):
            H.append((y<<(i*b))|sum(1<<(a*b+u0*v+j)for u0,x in enumerate(A)if x>>i&1))
    n=a*b+u*v
    X,Z=H[:u*b],H[u*b:]
    assert p.rank(X)==u*b and p.rank(Z)==a*v
    assert all((x&z).bit_count()%2==0 for x in X for z in Z)
    # Stacking both binary check systems may introduce shared row directions.
    assert n-p.rank(H)>=(a-u)*(b-v)
    return n,H
def new(f,index,seed):
    rng=random.Random(seed);rate=[.45,.57][index%2]
    mix=False;n=rng.randrange(345,591)
    if f=='RS-image':
        l=rng.randrange(43,94)
        n,h=reed_solomon(rng,l,round(l*rate));mix=True
    elif f=='polar-subset':
        # Unpunctured Arikan tensor with some information positions omitted.
        # Puncture the resulting code in fresh coordinates.
        n=rng.randrange(357,510);k=round(rate*n)
        order=sorted(rng.sample(range(512),512),key=lambda j:-j.bit_count())
        info=order[:k//2]+rng.sample(order[k//2:k+66],k-k//2)
        pts=rng.sample(range(512),n)
        G=[sum(1<<t for t,x in enumerate(pts)if x&u==x)for u in info]
        h=p.check_from_gen(n,G);mix=True
    elif f=='plotkin':
        a=n//2;n=a*2;v=round(a*rate)
        g=p.check_from_gen(a,p.random_rows(a,v+14,rng))
        b=p.check_from_gen(a,p.random_rows(a,v-14,rng))
        h=p.check_from_gen(n,[u|(u<<a)for u in g]+[u<<a for u in b]);mix=True
    elif f in ('interleaved-RA','serial-accumulators'):
        k=rng.randrange(117,247);n=3*k;h=[]
        for q in range(2):
            z=rng.sample(range(k),k);prev=0 if q==0 or f=='interleaved-RA'else k
            for i,j in enumerate(z):
                pos=k*(1+q)+i
                h.append((1<<(prev+j))|(1<<pos)|((1<<(pos-1))if i else 0))
    elif f=='shared-data':
        # Independent dense parity blocks, overlapping systematic positions.
        a=rng.randrange(103,201);b=rng.randrange(16,76);k=2*a+b;n=k+2*a;mix=True
        h=[(rng.getrandbits(a+b)<<(t*a))|(1<<(k+t*a+i))for t in range(2)for i in range(a)]
    elif f=='linked-sums':
        k=round(n*rate);h=p.sums(n,k,rng)
        h.extend(rng.getrandbits(n)for _ in range(rng.randrange(5,36)));mix=True
    elif f=='bicycle-two-axis':
        a=rng.randrange(11,21);b=rng.randrange(13,20);n=2*a*b
        S=[rng.sample(range(a*b),d)for d in (4,5)]
        h=[sum(1<<(t*a*b+((i+x//b)%a)*b+(j+x)%b)for t in range(2)for x in S[t])for i in range(a)for j in range(b)]
    elif f=='lift-dihedral':
        a=rng.randrange(23,61);n=12*a
        h=[]
        for q in range(3):
            shifts=rng.sample(range(2*a),6)
            for x in range(2*a):
                i,j=divmod(x,a)
                h.append(sum(1<<(t*2*a+(i^(y//a))*a+(j+(1-2*i)*(y%a))%a)for t,y in enumerate(shifts)))
    elif f.startswith('Tanner'):
        n=105*rng.randrange(3,8)
        h=hamming_positions(rng,n,4 if f=='Tanner-15x15' else 3)+hamming_positions(rng,n,4)
        h.extend(rng.getrandbits(n)for _ in range(rng.randrange(1,18)))
    elif f=='product-checks':n,h=outer_checks(rng)
    elif f.startswith('inner-'):
        if f=='inner-simplex':
            inner=[sum(1<<(j-1)for j in range(1,8)if j>>u&1)for u in range(3)]
            b=rng.randrange(53,106)
        elif f=='inner-RM16':
            inner=[65535]+[sum(1<<j for j in range(16)if j>>u&1) for u in range(4)]
            b=rng.randrange(27,54)
        else:
            assert f=='inner-BCH15'
            # Primitive narrow-sense binary length-15 code, roots alpha and alpha^3.
            a=[1]
            for t in range(14):a.append((a[-1]<<1)^(19 if a[-1]>=8 else 0))
            check=[sum(1<<j for j in range(15)if a[(j*power)%15]>>u&1)for u in range(4)for power in [1,3]]
            inner=p.check_from_gen(15,check);assert len(inner)==7
            b=rng.randrange(26,52)
        n,h=outer(rng,b,inner,round(b*len(inner)*rate));mix=True
    elif f=='cycle-intersection':
        n=rng.randrange(341,712)
        h=[]
        for t in range(2):
            a=rng.randrange(69,145)
            rows=[0]*a
            for i in range(n):
                u,v=rng.sample(range(a),2)
                rows[u]|=1<<i;rows[v]|=1<<i
            h.extend(x for x in rows if x)
    else:raise KeyError(f)
    return p.rawtext(n,p.scramble(n,h,rng,mix)),{}
def familiar(g,i,seed):
    if g in ('self-dual','circulant'):
        # All shorter even lengths down to 310 have appeared at rate one half.
        r=random.Random(seed);n=2*r.randrange(259,360)
        return p.create(g,i,n,n//2,r,True)
    return make(g,i,seed)
def build():
    label='sealed';deny=bank(label);ids=set();rows=[]
    assert len(set(FAMILIAR+NEW))==48
    for i,g in enumerate(FAMILIAR+NEW):
        for j in range(2):
            base=805830441+i*10000+500*j
            if g in FAMILIAR:
                h=admit(label,deny,ids,g,j+2,base,familiar,'familiar',f'{label}{i:02d}{j:02d}')
            else:h=admit(label,deny,ids,g,j,base,new,'different',f'{label}{i:02d}{j:02d}')
            rows.append(h)
        print(i,g,'ok',[(h['n'],h['k'],h['attempt'])for h in rows[-2:]],flush=True)
    print(freeze(Path(label+'.json'),rows))
if __name__=='__main__':build()
