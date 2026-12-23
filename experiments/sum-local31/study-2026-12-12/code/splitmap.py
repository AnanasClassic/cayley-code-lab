"""Replay train/validation/evaluation overlap from binary matrices. Python 3.10+."""
import csv,hashlib,collections,json,functools,sys,random,itertools,os
from pathlib import Path
C=collections.Counter
P=Path
def sha(data):return hashlib.sha256(data).hexdigest()
def dump(path,table):
    with open(path,'w',newline='')as f:
        d=csv.DictWriter(f,fieldnames=table[0].keys());d.writeheader();d.writerows(table)
def canonical(n,rows):
    a=rows[:];r=0
    for bit in reversed(range(n)):
        i=next((j for j in range(r,len(a)) if (a[j]>>bit)&1),None)
        if i is not None:
            v=a[i];a[i]=a[r];a[r]=v
            a=[u^v if j!=r and u>>bit&1 else u for j,u in enumerate(a)]
            r+=1
    return a[:r],sha('\n'.join(f'{v:0{n}b}'for v in a[:r]).encode())
def bits(x):
    while x:yield (x&-x).bit_length()-1;x&=x-1
def inv(n,rows):
    """Permutation-invariant, necessary, not sufficient. B a parity row basis.
    Eliminate BB^T and transform B at the same time. Rows with zero left
    side span the hull U. Partition coordinates by equality on U. For any
    two i,j in the same part C, solve BB^T z = B(e_i+e_j). B^T z is unique
    modulo U, so its Hamming weight on C up to complementation is intrinsic.
    Same for e_i alone in the all-zero part. Each multiset is order free."""
    r=len(rows)
    a=[sum(((x&y).bit_count()%2)<<j for j,y in enumerate(rows)) for x in rows]
    b=rows[:];piv=[];s=0
    for j in range(r):
        i=next((i for i in range(s,r) if (a[i]>>j)&1),None)
        if i is None:continue
        a[s],a[i]=a[i],a[s];b[s],b[i]=b[i],b[s]
        for i in range(r):
            if i!=s and a[i]>>j&1:a[i]^=a[s];b[i]^=b[s]
        piv.append(j);s+=1
    assert not any(a[s:])
    u=[0]*n
    for j,v in enumerate(b[s:]):
        for i in bits(v):u[i]|=1<<j
    classes=collections.defaultdict(list)
    for i,c in enumerate(u):classes[c].append(i)
    p=[0]*n
    for t,j in enumerate(piv):
        v=rows[j]
        for i in bits(b[t]):p[i]^=v
    parts=[]
    for c,ix in classes.items():
        mask=sum(1<<i for i in ix);l=len(ix)
        q=[p[i]&mask for i in ix]
        def wi(x):return min(x,l-x)
        weights=tuple(sorted(C(wi((x^y).bit_count()) for j,x in enumerate(q)for y in q[:j]).items()))
        single=tuple(sorted(x.bit_count()for x in q)) if c==0 else ()
        parts.append((int(c==0),l,weights,single))
    hull=b[s:]
    small=()
    if len(hull)<=15:
        code=[0]
        for x in hull:code.extend([v^x for v in code])
        small=tuple(sorted(C(x.bit_count()for x in code).items()))
    x=(n,r,r-s,sorted(parts),small)
    return r-s,sha(repr(x).encode())
def selftest():
    rr=random.Random(301101)
    ok=0
    for n in range(3,27):
        for j in range(8):
            b,_=canonical(n,[rr.getrandbits(n)for _ in range(rr.randrange(1,n))])
            if not b:continue
            u=list(range(n));rr.shuffle(u)
            v=[sum(1<<u[i]for i in bits(x))for x in b]
            for z in range(4*len(v)):
                i=rr.randrange(len(v));k=rr.randrange(len(v))
                if i!=k:v[i]^=v[k]
            assert inv(n,b)==inv(n,v)
            ok+=1
    print('invariance self-test',ok,flush=True)
STAGES='pano panolong divfit diverse divlong halfhour matdev matfit matlong matwork pointdev pointprobe pointhold pointlong pointclock'.split()
PAIRS=[('pano','panolong'),('divfit','diverse'),('divfit','divlong'),('diverse','divlong'),('divlong','halfhour'),('diverse','halfhour'),('matdev','matfit'),('matdev','matlong'),('matfit','matlong'),('divfit','matlong'),('diverse','matlong'),('matwork','matlong'),('pointdev','pointhold'),('pointprobe','pointhold'),('pointhold','pointlong'),('pointlong','pointclock')]
def read(s):
    if s=='github':
        a=json.load(open('ghcheck/benchmarks.json'))
        return [dict(id=r['id'],family=r['group'],n=r['n'],k=r['k'],sha256=r['H_sha256'])for r in a]
    return json.load(open(s+'.json'))
def content(x):
    if x['stage0']=='github':return Path('ghcheck/H',x['id']+'.txt').read_bytes()
    return Path('inputs',x['id']+'.txt').read_bytes()
def rec(x):
    b=content(x);assert sha(b)==x['sha256']
    h=b.splitlines();n=len(h[0]);assert all(len(u)==n and set(u)<=set(b'01')for u in h)
    B,R=canonical(n,[int(v,2) for v in h])
    assert (n,n-len(B))==(x['n'],x['k'])
    if x.get('rref_sha256'):assert R==x['rref_sha256'],x['id']
    return R,B
def analyze(stages=STAGES,pairs=PAIRS,suffix='split',extra=True):
    Path("tables").mkdir(exist_ok=True)
    table=[];seen={};st={};ex=[]
    for s in stages+(['github']if extra else []):
        st[s]=[]
        for x in read(s):
            x['stage0']=s
            key=x['sha256'];b=content(x);assert sha(b)==key
            if key not in seen:
                R,B=rec(x);seen[key]=R
            else:
                R=seen[key]
                if x.get('rref_sha256'):assert x['rref_sha256']==R
            i=dict(stage=s,id=x['id'],family=x['family'],n=x['n'],k=x['k'],seed=x.get('seed',x.get('source')),sha256=key,rref=R,hull=None,inv=None)
            table.append(i);st[s].append(i)
        print(s,len(st[s]),len(set(i['rref']for i in st[s])),flush=True)
    allpairs=list(pairs)+([('github',s)for s in ('divfit','diverse','matfit','matlong','pointhold')if s in st] if extra else [])
    allpairs+=[(s,s)for s in st]
    known={}
    def decorate(a):
        if a['rref']not in known:
            a['stage0']=a['stage'];R,B=rec(a);assert R==a['rref']
            known[R]=inv(a['n'],B)
            del a['stage0']
        a['hull'],a['inv']=known[a['rref']]
    def pair(s,t):
        A,B=st[s],st[t];ss={v['sha256']for v in A};rr={v['rref']for v in A}
        f={v['family']for v in A};g={v['family']for v in B}
        pairs=exact=similar=0
        z=collections.defaultdict(list)
        for j,a in enumerate(A):z[a['n'],a['k']].append((j,a))
        for k,b in enumerate(B):
            for j,a in z[b['n'],b['k']]:
                if s==t and k<=j:continue
                pairs+=1
                if b['rref']==a['rref']:exact+=1;continue
                decorate(a);decorate(b)
                if a['inv']==b['inv']:
                    similar+=1
                    ex.append(dict(A=s,B=t,first=a['id'],second=b['id'],family1=a['family'],family2=b['family'],n=a['n'],k=a['k'],hull=a['hull']))
        u=sum(v['sha256']in ss for v in B)if s!=t else len(A)-len(ss)
        y=sum(v['rref']in rr for v in B)if s!=t else len(A)-len(rr)
        return dict(first=s,second=t,count_a=len(A),count_b=len(B),raw_b_in_a=u,same_kernel_b_in_a=y,fam_a=len(f),fam_b=len(g),fam_common=len(f&g),pairs_nk=pairs,pairs_identical=exact,unresolved_perm_pairs=similar)
    def dumps():
        dump('tables/'+suffix+'-panels.csv',out)
        dump('tables/'+suffix+'-inputs.csv',table)
        if ex:dump('tables/'+suffix+'-unresolved.csv',ex)
    out=[]
    for s,t in allpairs:
        v=pair(s,t);out.append(v)
        print(s,t,'kernel',v['same_kernel_b_in_a'],'fam',v['fam_common'],'n,k',v['pairs_nk'],'unresolved',v['unresolved_perm_pairs'],flush=True)
        dumps()
    return out,table,ex
if __name__=='__main__':selftest();analyze()
