"""Replay all completed layers. Recompute sizes of joins, ranks, parity,
bounds and witnesses without the C++ representation. Optional independent
MacWilliams check of actual distinct projection counts in maccheck.py."""
import collections,json,itertools,math,operator,functools,os,sys,random,tempfile,subprocess
from math import comb
from pathlib import Path
import directaudit as da
import layeraudit as la
from coveraudit import gen,rank,price,brute
from roofgen import MODES as CHOICES, OPTIONS
from imageaudit import verify as orbitproof,decisions
from quotient import restrict
from twingen import MODES as PAIR
from bandgen import MODES as BAND
from cyclegen import MODES as CYCLIC
from cycleverify import pathproof, check
MODES=OPTIONS+list(CHOICES)+PAIR+BAND+CYCLIC+['prefixBare', 'prefixNull']
import gateverify,arcverify,integerverify
MODES+=['arc', 'arcPlain', 'arcLoose', 'arcFixed', 'arcShort', 'arcWide', 'arcMix', 'arcTry', 'arcHalf', 'arcBoost', 'intArc', 'intPlain', 'intFinal', 'intRaw', 'intLevel', 'intFixed', 'intCheap', 'intNarrow', 'intWide', 'intMix', 'intBoth', 'intBoost', 'intNull']
MODES+=['overHist', 'overPrefix', 'overGate', 'overFull', 'pairGate', 'pairFull', 'prefixGate', 'prefixFull', 'cycGate', 'cycFull']
def parse(text):
    standard=[];extra=[];sequence=[];choice=[];pin=None;orbit=None;comparison=[];ballot=None;extra_paths=[]
    for line in text.splitlines():
        p=line.split();c=p.pop(0)
        if c=='IN':extra[-1]['integer']=list(map(int,p))
        elif c=='AR':extra[-1]['arc']=list(map(int,p))
        elif c=='AP':extra_paths.append([int(p[0]),float(p[1]),float(p[2]),*map(int,p[3:])])
        elif c=='GA':
            v=extra[-1];v.setdefault('pins',{})[str(len(v['steps']))]=list(map(int,p))
        elif c=='BA':ballot=list(map(int,p))
        elif c=='BP':extra_paths.append([int(p[0]),float(p[1]),int(p[2])])
        elif c=='BH':
            v=extra[-1];v.setdefault('band',{})[str(len(v['steps']))]=[*map(int,p[:3]),float(p[3]),*map(int,p[4:])]
        elif c=='B':
            comparison.append([*map(int,p[:2]),*map(float,p[2:4]),*map(int,p[4:])])
        elif c=='O':
            assert orbit is None
            orbit=list(map(int,p))
        elif c=='I':
            extra[-1]['image']=[*map(int,p[:-1]),float(p[-1])]
        elif c=='D':
            z=extra[-1]
            z.setdefault('decision',{})[str(len(z['steps']))]=list(map(int,p))
        elif c=='X':
            assert pin is None
            pin=list(map(int,p))
        elif c=='K':
            assert extra[-1]['special']//10==1
            extra[-1]['close']=[int(p[0]),float(p[1])]
        elif c=='J':
            w,b,e,special,ns,size=p
            extra.append(dict(w=int(w),b=int(b),e=int(e),special=int(special),ns=float(ns),size=int(size),sets=[],steps=[]))
            sequence.append('J')
            if ballot is not None:
                assert int(special)==5
                extra[-1]['ballot']=ballot;ballot=None
            if orbit is not None:
                assert int(special)==4
                extra[-1]['orbit']=orbit
                orbit=None
            if pin is not None:
                assert int(special)//10==1
                extra[-1]['contract']=pin
                pin=None
        elif c=='V':
            q,s,ev,m,*u=map(int,p)
            assert m==len(u)
            extra[-1]['sets'].append([q,s,ev,u])
        elif c=='Y':extra[-1]['steps'].append([*map(int,p[:-1]),float(p[-1])])
        elif c=='Z':choice.append(p)
        else:
            if c=='P':sequence.append('P')
            standard.append(line)
    x=da.parse('\n'.join(standard))
    x.update(windows=extra,seq=sequence,choice=choice,comparison=comparison,extra_paths=extra_paths)
    return x
def counts(m,t,d,p,b):
    if t<2:return 0,0,0
    if d==5:
        from cutlib import constrained
        return constrained(m,t,p or 100,b or 5000000)
    if d==0:
        q=t-p
        assert 1<=p<=8 and 1<=q<=8
        u=comb(m-q,p);return u,comb(m-p,q),u
    if d==1:
        a=p;r=t-p;l=(a*m-1)//t;h=m-l-1
        assert 1<=p<=8 and 1<=r<=8 and (a-1)*m<t*l<a*m and l>=a and h>=r and 1<=b<=l
        z=[comb(h+min(b,m-i)-1,r)for i in range(0,m,b)]
        return sum(z),m*comb(l-1,a-1),max(z)
    if d==2:
        l=m//2;r=m-l
        assert p in(t*l//m,(t*l+m-1)//m) and 1<=p<=8 and 1<=t-p<=8
        v=l if l==r and p==t-p else m
        u=comb(l,p);return u*v,comb(r,t-p)*v,u
    assert d in(3,4)
    q=t-p+1+int(d==4)
    assert 2<=p<=min(8,t-1,b)and 2<=q<=min(8,t-1,m-b)
    terms=[comb(b,p),comb(m-b,q)]
    queries=comb(m-p,t-p)+comb(m-q,t-q)
    if d==4:
        terms.append(comb(b,p-1));queries+=comb(m-b,q-1)
    return sum(terms),queries,max(terms)
def validate_case(info,r,method,truth=None,seconds=1e9):
    n,h,g,col=info;k=len(g);even=int(all(not(x.bit_count()&1)for x in g))
    assert (r['n'],r['k'],r['even'])==(n,k,even)
    assert len(r['seq'])<=r['stages'] and r['seq'].count('P')==len(r['plans'])and r['seq'].count('J')==len(r['windows'])
    la.audit(info,dict(r,words=[],events=[],A=0,status='plan',cost=r['total_requested']),'classic',None,seconds)
    d=n+1;last=0
    for t,w,s in r['events']:
        assert 0<=last<=t<=seconds+1e-8 and w<d
        assert w==len(s)==len(set(s)) and min(s)>=1 and max(s)<=n
        x=sum(1<<(j-1)for j in s)
        assert not any((x&z).bit_count()%2 for z in h)
        if truth:assert w>=truth[0]
        d=w;last=t
    assert (d if d<=n else 0)==r['d']
    lb=1+even;last=0;charge=0
    plan=iter(r['plans']);frame=iter(r['windows'])
    def setbound(x,bound,t):
        nonlocal lb,last
        if even:x+=x%2
        lb=max(lb,min(d,x))
        assert lb==min(d,bound),(lb,d,bound)
        assert last<=t<=seconds+.001;last=t
    def cost(s,q):return price(k,s,q) if q else 0
    pending=None
    for typ in r['seq']:
        if typ=='P':
            u=next(plan);levels=[0]*len(u['sets'])
            for j,q,c,cert,lower,t in u['steps']:
                s,maxq=u['items'][j]
                assert 0<=j<len(levels)and levels[j]<q<=maxq
                assert cost(s,q)-cost(s,levels[j])==c
                levels[j]=q;charge+=c
                total=sum(x*(y+y%2*int(bool(z))) for x,y,z in zip(u['mult'],levels,u['dual']))
                assert total==cert
                value=(total+u['b']-1)//u['b']
                if any(i>item[0]for i,item in zip(levels,u['items'])):value=n+1
                setbound(value,lower,t)
            continue
        v=next(frame);b=v['b'];load=collections.Counter();a=len(v['sets']);e=v['e']
        assert 0<=e<=a==v['size'] and b>0
        kind,sub=divmod(v['special'],10)
        assert 0<=kind<=2 and 0<=sub<=7
        period=1
        if sub==7:
            assert not kind
            integerverify.verify(info,v,method)
        elif sub==6:
            assert not kind
            arcverify.verify(info,v,method)
        elif sub==5:
            assert not kind
            period=pathproof(info,v)
        elif sub==4:
            assert not kind
            period,img=orbitproof(info,v)
        else:assert 'orbit'not in v and 'image'not in v
        if kind==2:
            assert pending and not pending[3] and lb>=v['w'] and pending[4]==v['w']
            ccol,kk,blocked=pending[:3]
            pending=None
        else:
            ccol,kk,blocked=col,k,set()
        for i,(q,s,ev,u) in enumerate(v['sets']):
            assert len(set(u))==len(u) and 1<=min(u)<=max(u)<=n
            assert 0<q<=len(u)+1 and q<=17+ev
            assert not (set(u)&blocked)
            assert rank(ccol[j-1]for j in u)==s and kk-s<=12 and len(u)-s<=22
            assert int(not functools.reduce(operator.xor,(ccol[j-1]for j in u),0))==ev
            if ev:assert not q%2
            if i<e:assert ev
            load.update(u)
        assert max(load.values())<=b
        if sub in (6,7):pass
        elif sub in (4,5):assert period>1
        elif kind!=1:assert sum(z[0]for z in v['sets'])>b*v['w']
        else:pending=(*restrict(col,k,v,method),v['w'])
        if sub==1:assert a==3 and b==2 and all(x==2 for x in load.values())
        if sub==2:assert a==2 and b==1 and len(load)==n-len(blocked) and not functools.reduce(operator.xor,ccol,0)
        levels=[0]*a
        restricted=False
        for idx,(j,t,mode,p,B,skipped,build,look,comp,match,tests,peak,cert,lower,timer) in enumerate(v['steps']):
            q,s,ev,u=v['sets'][j];m=len(u)
            assert 0<=j<a and t==levels[j]<q and t<=16
            assert not (ev and t%2)
            if skipped:
                assert t>=d and build==look==tests==match==peak==comp==0
            else:
                expected_rows=gateverify.derive(v,levels,j,lb,ccol,kk,even,'overFull' if sub not in (6,7) and method in ['arc', 'arcPlain', 'arcLoose', 'arcFixed', 'arcShort', 'arcWide', 'arcMix', 'arcTry', 'arcHalf', 'arcBoost', 'intArc', 'intPlain', 'intFinal', 'intRaw', 'intLevel', 'intFixed', 'intCheap', 'intNarrow', 'intWide', 'intMix', 'intBoth', 'intBoost', 'intNull'] else method)
                assert v.get('pins',{}).get(str(idx),[0])==[len(expected_rows)]+[b for r in expected_rows for b in r[:2]]
                if expected_rows:restricted=True
                if sub==7:
                    assert mode==10
                    expected=integerverify.check(v,levels,j,t,idx,p,n)
                elif sub==6:
                    assert mode==10
                    expected=arcverify.check(v,levels,j,t,idx,p,n)
                elif mode==10:expected=check(v,levels,j,t,idx,p,n)
                else:expected=counts(m,t,mode,p,B)if mode!=9 else decisions(m,t,mode,p,B,v,idx)
                assert expected==(build,look,peak),(m,t,mode,p,B,(build,look,peak),expected)
                assert tests==match*(1<<(kk-s))
                assert 0<=match<=comb(m,t)*({1:t,2:m}.get(mode,1))
                if not t:assert match==1
                if t>=2 and not(mode==10 and p>=6):assert comp>=match
            levels[j]+=1+ev
            assert sum(levels)==cert
            value=(cert*period+b-1)//b
            if levels[j]>m:value=n+1
            if restricted or sub==5 or (sub<4 and method in ['overlap', 'overlapall', 'overlapraw', 'bandall', 'concert', 'overHist', 'overPrefix', 'overGate', 'overFull']+['arc', 'arcPlain', 'arcLoose', 'arcFixed', 'arcShort', 'arcWide', 'arcMix', 'arcTry', 'arcHalf', 'arcBoost', 'intArc', 'intPlain', 'intFinal', 'intRaw', 'intLevel', 'intFixed', 'intCheap', 'intNarrow', 'intWide', 'intMix', 'intBoth', 'intBoost', 'intNull']):value=min(v["w"]+1,value)
            if sub==6:value=arcverify.lower(v,levels)
            if sub==7:value=integerverify.lower(v,levels)
            if kind==2:value=(v['w']+1 if value>v['w'] else lb)
            setbound(value,lower,timer)
        if 'image'in v:
            assert sub==4 and img is not None and levels==[q for q,*_ in v['sets']]
            setbound(v['w']+1,*v['image'][-2:])
        if 'close'in v:
            assert kind==1 and pending[3] and lb>=v['w']
            setbound(v['w']+1,*v['close'])
            pending=None
    assert charge==r['charged']<=r['seen']
    assert lb==r['lower'],(d,lb,r)
    if truth:assert lb<=truth[0]
    if r['status']=='exact':
        assert d==lb and r['events']
        if truth:assert d==truth[0]
    else:assert r['status']=='timeout'
    return d
def quick(ncases=380):
    exe=os.environ.get('EXTEND_EXE','build/extend')
    rng=random.Random(274420918)
    seen=collections.Counter();cases=runs=steps=pro=0
    with tempfile.TemporaryDirectory(dir='build')as tmp:
        path=Path(tmp)/'H.txt'
        for i in range(ncases):
            n=rng.randrange(3,52) if i%7 else rng.choice([66,87,123,128,135,150,184,199,254,256])
            k=rng.randint(1,min(n-1,16 if i%7 else 11))
            data=[(1<<(k+j))+rng.getrandbits(k)for j in range(n-k)]
            if i%11==1:data+=rng.choices(data,k=5)+[0]
            if i%11==2:data.append((1<<n)-1)
            if i%11==3:data=[x if not x.bit_count()%2 else x^1 for x in data]
            if i%11==4:data=[(1<<(k+j))+(1<<rng.randrange(k))for j in range(n-k)]
            raw=('\n'.join(f'{x:0{n}b}'for x in data)+'\n').encode()
            info=gen(raw)
            if not info[2]:continue
            path.write_bytes(raw);cases+=1
            truth=brute(info[2])
            for m in MODES:
                cmd=[exe,str(path),m,str(rng.randrange(2**32)),'3','0','5',str(i%2)]
                result=subprocess.run(cmd,capture_output=True,text=True)
                if result.returncode:raise ValueError((cmd,result.stderr,result.stdout[-400:],raw[:260]))
                rec=parse(result.stdout)
                try:validate_case(info,rec,m,truth,seconds=3)
                except BaseException:
                    print('ERROR',i,cmd,truth[0],result.stdout,flush=True);raise
                assert rec['status']=='exact',(cmd,rec)
                runs+=1;steps+=sum(len(p['steps']) for p in rec['windows'])
                if rec['windows']:pro+=1
                seen.update(p['special']for p in rec['windows'])
    print(dict(matrices=cases,runs=runs,projected=pro,steps=steps,plans=seen))
if __name__=='__main__':quick(int(sys.argv[1])if len(sys.argv)>1 else 380)
