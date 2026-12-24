from certify import driver,clock,read,Verify,member,need
from assure import chance,advance,stop,Evidence,SCALE
from itertools import accumulate
from fractions import Fraction as F
from random import Random
from coveraudit import gen,rank
from tempfile import TemporaryDirectory
from pathlib import Path
from collections import Counter
import os,json

def test_log(q,path,brute=False,full=False,known=None):
    n,H=read(path);r=sum(bool(x)for x in H);D=q['D']
    g=q['space'];r=n-r if g=='kernel'else r
    assert (q['n'],q['r'])==(n,r)and 0<r<=n
    if brute:
        if g=='kernel':basis=gen(Path(path).read_bytes())[2]
        else:basis=[x for x in H if x]
        assert len(basis)==r<=19
        words=[0]
        for x in basis:words+= [v^x for v in words]
        assert len(words)==1<<r
        values=[x for x in words if 0<x.bit_count()<=D]
        known=rank(values)
    b=q['breadth'];L=[[]for _ in range(q['projections']+1)]
    for j,w in q['changes']:
        x=int(w,16)
        assert 0<x<1<<n and x.bit_count()<=D
        assert member(H,x)if g=='row'else not any((x&y).bit_count()%2 for y in H)
        L[j].append(x)
    assert len(q['log'])==q['projections'] and len(q['log'])//b==q['rounds']
    assert sum(1-v[11]for v in q['log'])==q['unfinished']
    law=chance;allok=True
    if q['cells']:
        from coverpairs import choose,from_cells
        pattern=tuple(q['cells'])
        law=lambda n,d,m,a:from_cells(n,d,m,a,pattern)
        if q['log']:
            m,a=q['log'][0][1:3]
            assert pattern==choose(n,D,m,a,q['pack']) and 1<<b==len(pattern)
    if q['masks']:
        assert len(q['masks'])==q['projections']
        if q['cells']:
            for i in range(q['rounds']):
                freq=[0]*(1<<b);code=[0]*n
                for j,vec in enumerate(q['masks'][b*i:b*(i+1)]):
                    for ix in vec:code[ix-1]|=1<<j
                for x in code:freq[x]+=1
                assert tuple(freq)==pattern
    received=[];first=base=None;tlast=0;snap=None;seen=set()
    certified=None;premature=disproved=0;truth=None
    def profile(rows):
        C=[0]*n;Y=[];area=0
        for v in sorted(rows,key=int.bit_count):
            x=v
            while x:
                i=x.bit_length()-1
                if C[i]:x^=C[i]
                else:Y.append(v);C[i]=x;break
        return Y,[len(Y),sum(x.bit_count()for x in Y),min((x.bit_count()for x in Y),default=n+1)]
    for j,xs in enumerate(L):
        if j==0 or xs:
            received+=xs;out,expected=profile(received)
        if j==0:
            assert q['init']==expected
            a=Evidence(n,r,D,*expected[:2],mode=q['goal'],alpha=F(q['alpha']),stake=F(q['stake']),coverage=law).initial(expected[2])
        else:
            (t,m,y,k,h,par,joined,pruned,exam,hits,queries,ok,u,s,w,time,arrive)=q['log'][j-1]
            assert t==j and r==k+h and k+par==m and 0<=hits<=exam<=q['visits'] and 0<=pruned<=joined
            assert arrive>=time>=tlast and arrive<=q['wall'];tlast=time
            assert expected==[u,s,w]
            if q['masks']:
                mask=q['masks'][j-1]
                assert len(mask)==m and len(set(mask))==m and all(0<i<=n for i in mask)
                T=sum(1<<(i-1)for i in mask)
                assert all((T&x).bit_count()<=y for x in xs)
                if brute:
                    assert rank(v&T for v in basis)==k
                    selected=[x for x in values if (x&T).bit_count()<=y]
                    assert hits<=len(selected)
                    if ok:
                        assert len(selected)==hits
                        assert profile(received+selected)[1]==expected
            allok &= bool(ok)
            if not j%b:
                a.update(m,y,allok,u,s,w);allok=True
        if not j%b and a.first==j//b:
            first=j//b
            if known is not None:
                if q['goal']=='minimum':
                    premature+=a.lower>min((t.bit_count()for t in words[1:]))
                elif q['goal']=='span':premature+=expected[0]!=known
                elif brute:premature+=profile(values)[1]!=expected
        if not j%b and a.basic==j//b:base=j//b
        if known is not None and truth is None and expected[0]==known:truth=j
    assert first==q['first']and base==q['fixed_first']and q['final']==expected
    assert set(int(x,16)for x in q['basis'])==set(out)
    assert q['best']==(expected[-1]if out else None)
    if q['best']:
        x=sum(1<<(i-1) for i in q['columns_1based'])
        assert x in received and q['best']==x.bit_count()
    for k,v in a.report().items():assert q[k]==v,(k,q[k],v)
    if known is not None:assert q['final'][0]<=known
    return first,base,truth,premature
def test(exe='build/spectra'):
    rng=Random(143799);count=Counter();errors=0
    with TemporaryDirectory()as root:
        path=Path(root)/'sample.txt'
        for i in range(72):
            n=(7,11,13,16,19,21,24,27)[i%8]
            r=max(n-14, min(13,n//2+rng.randint(-2,1)))
            x=[rng.getrandbits(n)for _ in range(r)]
            while rank(x)<r:x=[rng.getrandbits(n)for _ in range(r)]
            if i%2:x.append(x[0]^x[-1])
            path.write_text(''.join(f"{z:0{n}b}"[::-1]+"\n"for z in x))
            for space in ('kernel','row'):
                for goal in ('span','profile','minimum'):
                    d=rng.randint(2,min(n,n//2+2));extra=bool(i%2)
                    plan=lambda t,z:(rng.randint(0,n),rng.randrange(5))
                    q=driver(path,exe=exe,space=space,D=d,goal=goal,limit=6,seed=rng.getrandbits(63),seconds=3.,
                            pilot=i%3,visits=15 if i%4==0 else 2000000,batch=1+i%3,plan=plan,
                            extra=True,show=True,full=True,alpha=F(1,10000000))
                    a,b,t,u=test_log(q,path,brute=True,full=True)
                    count[goal]+=1;count['masks']+=q['rounds'];count['aborts']+=q['aborted'];count['flagged']+=int(a is not None)
                    errors+=u
        print('small replay',dict(count),'false flags',errors)
        count=Counter()
        for i in range(24):
            for choice in ('one','two','three','pick','best3'):
                for goal in ('span','profile','minimum'):
                    q=driver(path,exe=exe,space=('kernel'if i%2 else 'row'),D=5+i%8,goal=goal,limit=9,seed=rng.getrandbits(63),seconds=3.,
                            pilot=i%3,visits=144 if i%4==0 else 2000000,batch=1+i%3,method=(i+1,i%5),pack=choice,
                            extra=True,show=True,full=True,alpha=F(1,10000000))
                    a,b,t,u=test_log(q,path,brute=True,full=True)
                    count[goal]+=1;count['masks']+=q['projections'];count['aborts']+=q['unfinished'];count['flagged']+=int(a is not None)
                    errors+=u
        print('coordinated masks',dict(count),'total false flags',errors)
        path.write_text('0011\n1100\n')
        q=driver(path,exe=exe,space='kernel',D=2,goal='minimum',seed='device',method='4:5',show=True,extra=True)
        assert q['best']==q['lower']==q['exact_lower']==2 and q['deterministic']
        print('device smoke passed')
        for s in ('0011\n110\n','1002\n','1100\n1100\n','', '0'*1025+'\n'):
            path.write_text(s)
            try:g=driver(path,exe=exe,space='row',D=2,seed='device')
            except ValueError:assert s!='1100\n1100\n'
            else:assert s=='1100\n1100\n'and g['best']==2
        print('malformed input and redundant row tests passed')
if __name__=="__main__":test(os.environ.get('SPECTRA','build/spectra'))
