from protectplan import arms,Path,json,locations,types
from protectaudit import unpack,exact,r0,columns
from panostats import load,write,weight
from neightune import check_counter
from math import comb
from statistics import mean
from pairpanel import analyze
from collections import Counter
label='protecthold'
def kind(h):
    x=h['params']['location']
    return 'near' if x in (7,12,16)else 'close'if x in (0,3)else 'rest'
def analyze_one(p,H,r):
    h=r['name'];K=H[h]['k'];n=H[h]['n'];rank=n-K;v=H[h];z=r['counts'];T=z['record'];m=r['method'].removeprefix('z-')
    assert z['chosen']==m
    def allof(what):return [z[2:]for z in T if z[:2]==['F',what]]
    def fetch(what):
        a=allof(what);assert len(a)==1,(what,h,m)
        return a[0]
    start=fetch('hedge')
    view,mode,res,A,D,u,before=map(int,start[:-1]);elapsed=float(start[-1])
    expected='e-'+'-'.join(start[:6])+'-'
    family=tilt=asked=pushed=filled=passed=missed=trades=0
    code=[];views=[]
    if m.startswith("f-"):
        f=m.split('-')
        family,tilt=map(int,f[7:9])
        tilt-=5
        m='e-'+'-'.join(f[1:7]+f[9:])
    if m.startswith('e-'):assert m.startswith(expected);m=m[len(expected):]
    else:assert view==mode==0
    assert m.startswith('t-')
    style,width,it,cap,frac,pad,rule,g,c,t,fifo,keep,a,s,x=map(int,m[2:].split('-'))
    details=fetch('local')
    q,d,rounds,b,f,passes,found,ind,local,rd,closure,fixed,mobile,left,live,k,resid,cycles,prep,swaps=map(int,details[:-1])
    assert (d,rounds,b,f)==(width,it,cap,frac)and q==(style if closure else 0)
    assert 0<=ind<=min(found,n-K)and 0<=rd<=local<=n and fixed==min(rd,(cap*K+50)//100,K-12)
    assert mobile==K-fixed and left==(fixed*frac+50)//100 and k==mobile+left
    assert 0<=fixed<=closure and live==n-closure-mobile and resid==(live if live>=80 and not left else n-K)
    if q:assert (passes==rounds or passes==4)and swaps+prep==z['swaps'] and cycles==(z['bases']+2047)//2048
    else:assert cycles==prep==swaps==0 and k==K and live==n-K
    P,G2,G3,G4=map(int,fetch('grade'))
    assert P==pad==3 and G2+G3+G4==z['checks']-K*(K+1)//2
    arg='a-'+'-'.join(m[2:].split('-')[6:])
    check_counter({h:{'k':k}},{**r,'method':arg})
    events=[e for e in T if e[0]=='U'or e[:2]==['F','lift']]
    assert len(events)==len(r['events'])
    trace=[];ini=n+1;pre=n+1;curr=0
    for v0,(tm,y,ids)in zip(events,r['events']):
        if v0[0]=='U':
            _,time,wt,d,bs,cc,*_=v0;bb=int(bs);cc=int(cc)
            assert bb>=curr and cc<=z['checks']and bb<=z['bases']
            if bb:assert int(d)in (2,3,4) and cc>comb(K+1,2)
            else:ini=y;pre=y
            curr=bb;trace.append((bb,cc,y,ids))
        else:
            assert not curr
            _,_,time,wt,*ctr=v0;pre=y;trace.append((0,tuple(ctr),y,ids))
        assert float(time)==tm and int(wt)==y
    assert pre==before and pre<=ini<=n
    active=closure>0 and (view or mode)
    assert bool(active)==bool(allof('zone'))
    target=v['params']['inserted'];nvisit=steps=tests=hits=full=0
    zone=0;ztime=0;prev=ini;outer=0;exact_w=1025;ker=0;done=0;outside=0;radius=-1
    if active:
        tz=fetch('zone')
        size,span,ker,dim,outside,radius,done,nvisit,exact_w,prev=map(int,tz[:10]);ztime=float(tz[10]);bits=list(map(int,tz[11:]))
        assert 0<size==closure==len(bits)==len(set(bits)) and min(bits)>=1 and max(bits)<=n
        zone=sum(1<<(i-1)for i in bits)
        assert r0(h,zone)==span==size-ker and dim==K-ker and outside==rank-span
        assert prev==min(ini,exact_w) and before<=prev and ztime<=elapsed
        assert radius==(-1 if not mode or ker>17 else 4 if mode>=2 and ker<=8 and outside>=32 else 0)
        if done:assert exact(h,zone,radius)==(ker,exact_w,nvisit)
        if view:
            steps,tests,hits,full,outer,pre=map(int,fetch('outer')[:-1])
            assert pre==before==min(prev,outer)
            assert len(allof('pairs'))==len(allof('clip'))
            V=0;last=1025
            for j,q0 in enumerate(allof('clip')):
                i,erased,sc,projected,rcount,ct,best,d=map(int,q0[:8])
                T0=unpack(q0[8]);assert T0.bit_length()<=n and T0.bit_count()==erased and r0(h,T0)==sc
                assert i==j<A and 0<=ct<=D and rcount==rank-sc and projected==K-(erased-sc)
                if view==3:assert T0==zone and projected==dim
                else:
                    assert erased==sc==(0 if view==4 else min(span,max(0,rank-res)))
                    if view==1:assert T0&~zone==0
                k0,mode0,f0,addr,bits0,threshold,queries,inserts,size,miss,hits0,trace0,swaps0=map(int,allof('pairs')[i])
                assert (k0,mode0,f0)==(i,family,tilt)
                views.append(q0[8]);code.append(str(trace0));trades+=swaps0
                if family&1:
                    L=K//2
                    assert queries==ct*comb(K-L+1,2) and inserts==ct*comb(L+1,2)
                    assert 0<=size<=8*queries and 0<=miss<=queries
                    if family&2:assert hits0==queries
                    else:assert miss==0 and 0<=hits0<=size
                    if ct:
                        assert 0<addr<=14 and bits0==min(rcount-addr,64) and threshold==(u*bits0+32)//64
                    asked+=queries;pushed+=inserts;filled+=size;passed+=hits0;missed+=miss
                else:assert queries==inserts==hits0==0
                V+=ct;last=min(last,best)
            assert V==steps and last==outer
            haspairs=not(family&1)or bool(family&8)
            assert tests==8*asked+V*comb((dim if view==3 else K)+1,2)*haspairs
            if not haspairs:assert passed==hits
            assert full==hits*(1<<ker if view==3 and ker<=3 else 1)
            if u==66:assert full==hits==tests
        else:assert prev==before
    else:assert before==ini
    r0w=weight(r,p['seconds']);assert r0w<=before
    return dict(name=h,n=n,k=K,family=v['family'],group=kind(v),block=v['params']['block'],location=v['params']['location'],
          target=target,seed=r['seed'],method=r['method'],job=r['job'],cpu=r['cpu'],wall=r0w,prelim=before,initial=ini,inside=prev,
          s05=weight(r,.5),s01=weight(r,.1),setup=elapsed,inner_time=ztime,start=float(details[-1]),closure=closure,fixed=fixed,
          kernel=ker,parities=outside,radius=radius,complete=done,visits=nvisit,inner_min=exact_w,tests=tests,steps=steps,
          calls=hits,full=full,outer_min=outer,bases=z['bases'],bases_s=z['bases']/r['wall'],speed=z['quick']/r['wall'],
          order=family,tilt=tilt,asked=asked,pushed=pushed,filled=filled,passed=passed,missed=missed,trades=trades,
          completed=int(steps==A*D),prefix='/'.join(code),views='/'.join(views),elapsed=r['wall'],zone=hex(zone)),trace
