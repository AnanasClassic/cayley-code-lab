"""Independent arithmetic, rank, time, coverage and exhaustive audits of coverdense."""
import collections,functools,hashlib,itertools,json,math,os,random,subprocess,sys,tempfile
from pathlib import Path
from math import comb
exe='build/coverdense'
modes='bz reduced same balanced single mix joint limited dual optimal hybrid classic'.split()
def rank(rows):
    basis={}
    for x in rows:
        while x:
            j=x.bit_length()
            if j in basis:x^=basis[j]
            else:basis[j]=x;break
    return len(basis)
def gen(raw):
    a=[int(s[::-1],2)for s in raw.splitlines()];n=len(raw.splitlines()[0])
    h=a[:];p=[];f=[]
    for j in range(n):
        i=len(p);x=next((x for x in range(i,len(a))if a[x]>>j&1),None)
        if x is None:f.append(j);continue
        p.append(j);a[x],a[i]=a[i],a[x]
        for x in range(len(a)):
            if x!=i and a[x]>>j&1:a[x]^=a[i]
    g=[(1<<j)+sum(1<<pos for i,pos in enumerate(p) if a[i]>>j&1) for j in f]
    assert all(not ((b&u).bit_count()&1)for b in h for u in g)
    return n,h,g,[sum(((x>>j)&1)<<i for i,x in enumerate(g))for j in range(n)]
def brute(g):
    assert len(g)<=21
    x=0;m=1<<20;l=set()
    for i in range(1,1<<len(g)):
        x^=g[(i&-i).bit_length()-1];w=x.bit_count()
        if w<m:m=w;l=set()
        if w==m:l.add(x)
    return m,l
def price(k,s,q):
    return sum(comb(s,j)for j in range(q))*(1<<(k-s))-1
def independent_opt(gcols,k,w,B):
    # Enumerate feasible sorted profiles by the matroid union inequalities for all subsets.
    n=len(gcols)
    byrank=[n+1]*(k+1)
    for m in range(1<<n):
        r=rank(x for j,x in enumerate(gcols)if m>>j&1)
        byrank[r]=min(byrank[r],n-m.bit_count())
    best=price(k,k,min(k,w)+1)
    for b in range(1,B+1):
        need=b*w+1
        bounds=[min(i*t+b*c for t,c in enumerate(byrank))for i in range(need+1)]
        @functools.lru_cache(None)
        def rec(i,u,r,sz):
            if r==0:return 0
            c=1<<40
            for s in range(1,min(sz,bounds[i+1]-u)+1):
                for q in range(1,min(r,s)+1):
                    p=price(k,s,q)
                    if p<best:c=min(c,p+rec(i+1,u+s,r-q,s))
            return c
        best=min(best,rec(0,0,need,k))
    return best
def parse(text):
    out=dict(plans=[],events=[],words=[])
    for line in text.splitlines():
        p=line.split();m=p.pop(0)
        if m=='P':
            s=p[2].split(':')
            out['plans'].append(dict(w=int(p[0]),cost=int(p[1]),b=int(s[0]),items=[list(map(int,t.split(',')))for t in s[1:]],sets=[]))
        elif m=='T':out['plans'][-1]['sets'].append(list(map(int,p)))
        elif m=='R':
            keys='status n k covered d A completed cost setup kernel first best_time inside calls failures augment visits'.split()
            assert len(keys)==len(p)
            out.update({k:(str if k=='status' else float if 8<=i<13 else int)(x)for i,(k,x)in enumerate(zip(keys,p))})
        elif m=='W':out['words'].append(list(map(int,p)))
        elif m=='E':out['events'].append([float(p[0]),int(p[1]),list(map(int,p[2:]))])
        else:raise ValueError(line)
    assert 'status'in out
    return out
def audit(info,row,method,truth=None,seconds=1e9):
    n,h,g,cols=info;k=len(g);assert (n,k)==(row['n'],row['k'])
    def word(s,w):
        assert len(set(s))==len(s)==w and w>0 and min(s)>=1 and max(s)<=n
        x=sum(1<<(j-1)for j in s)
        assert not any((x&a).bit_count()&1 for a in h)
        return x
    assert len(row['words'])==row['A']
    words={word(s,row['d'])for s in row['words']}
    assert len(words)==row['A']
    for t,w,s in row['events']:
        assert 0<=t<seconds;word(s,w)
    if row['events']:
        assert row['events'][-1][1]==row['d']
        assert word(row['events'][-1][2],row['d']) in words
    for p in row['plans']:
        assert len(p['sets'])==len(p['items'])
        cnt=collections.Counter();cost=total=0
        for (s,q),T in zip(p['items'],p['sets']):
            assert len(T)==s==rank(cols[i-1]for i in T)
            assert all(1<=i<=n for i in T)
            assert 0<q<=s+1
            cnt.update(T);total+=q
            if method=='bz':q+=k-s;s=k
            cost+=price(k,s,q)
        assert max(cnt.values(),default=0)<=p['b']
        assert total>p['b']*p['w']or p['items']==[[k,k+1]]
        assert p['cost']==cost
    assert sum(p['cost']for p in row['plans'])==row['cost']
    if row['status'] in ('exact','lower'):
        assert row['covered']==row['plans'][-1]['w'] and row['completed']==row['cost']
        if row['status']=='exact':assert 0<row['d']<=row['covered'] and words
        else:assert row['d']==row['A']==0
        if truth:
            d,x=truth
            if d<=row['covered']:assert row['d']==d and x==words
            else:assert row['status']=='lower'
    else:assert row['status']in ('timeout','plan')
    return words
def quick(M,thin=0):
    rng=random.Random(632165155)
    count=witness=fail=visits=aug=opt=0
    tests=[]
    for idx in range(M):
        n=rng.randrange(3,12)if idx<M//2 else rng.randrange(7,33)
        k=rng.randrange(1,min(n,14 if n>=12 else 5)+1)
        r=n-k
        rows=[]
        for i in range(r):
            x=rng.getrandbits(k)
            if idx%5==1:x=0
            if idx%5==2:x=1<<rng.randrange(k)
            if idx%5==3:x&=(1<<max(1,k//3))-1
            rows.append((1<<(k+i))|x)
        if rows and idx%4==0:rows+=rng.choices(rows,k=rng.randrange(1,n))
        if not rows or idx%3==0:rows+=[0]
        tests.append(('\n'.join(f'{x:0{n}b}'for x in rows)+'\n').encode())
    tests.extend(Path('inputs',f'small{i:03d}.txt').read_bytes() for i in range(8))
    # exercise all parity limbs, tail bit positions, and n=256
    for n in (64,65,127,128,129,192,193,248,255,256):
        k=9
        tests.append(('\n'.join(f'{(1<<(k+i))|rng.getrandbits(k):0{n}b}'for i in range(n-k))+'\n').encode())
    with tempfile.TemporaryDirectory(dir='..')as d:
        fname=Path(d)/'toy.txt'
        for i,raw in enumerate(tests):
            fname.write_bytes(raw);info=gen(raw);n,h,g,cols=info
            d,x=truth=brute(g)
            choices=[-1,rng.randint(0,n),d,max(0,d-1),min(n,d+1)]
            for j,m in enumerate(modes):
                if thin and m not in ('limited','dual','optimal'):continue
                w=choices[(i+j)%len(choices)] if n<40 else d
                B=3 if n<=11 else 4
                cmd=[exe,str(fname),m,str(w),str(B),'2','0',str(11+i)]
                z=subprocess.run(cmd,capture_output=True,text=True)
                if z.returncode:raise AssertionError((cmd,z.stderr,z.stdout[:200],raw[:400]))
                row=parse(z.stdout)
                if row['status']=='timeout':raise ValueError((cmd,row))
                words=audit(info,row,m,truth,2)
                if m in ('limited','dual','optimal') and n<=11:
                    for p in row['plans']:
                        v=independent_opt(cols,len(g),p['w'],B if m!='optimal' else 8)
                        assert v==p['cost'],(i,m,v,p,raw);opt+=1
                witness+=len(words);count+=1;fail+=row['failures'];visits+=row['visits'];aug+=row['augment']
    print(dict(cases=len(tests),runs=count,supports=witness,rank_cuts=fail,augments=aug,branches=visits,optimum_checks=opt))
if __name__=='__main__':
    exe=os.environ.get('COVER_EXE',exe)
    quick(int(sys.argv[1])if len(sys.argv)>1 else 260,len(sys.argv)>2)

