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
            V=0;last=1025
            for j,q0 in enumerate(allof('clip')):
                i,erased,sc,projected,rcount,ct,best,d=map(int,q0[:8])
                T0=unpack(q0[8]);assert T0.bit_length()<=n and T0.bit_count()==erased and r0(h,T0)==sc
                assert i==j<A and 0<=ct<=D and rcount==rank-sc and projected==K-(erased-sc)
                if view==3:assert T0==zone and projected==dim
                else:
                    assert erased==sc==(0 if view==4 else min(span,max(0,rank-res)))
                    if view==1:assert T0&~zone==0
                V+=ct;last=min(last,best)
            assert V==steps and last==outer
            assert tests==V*comb((dim if view==3 else K)+1,2)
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
          elapsed=r['wall'],zone=hex(zone)),trace
def audit():
    p,H,M,S,rows=load(label);A=arms()
    assert len(rows)==len(set(A.values()))*1080 and len(H)==360 and len(S)==3 and set(M)==set(A.values())
    assert Counter(v['family']for v in H.values())==Counter({a+'-'+str(q):9 for a in types for q in locations})and p['seconds']==1.75
    table={};traces={};records=[]
    for i,r in enumerate(rows):
        if i%5000==0:print('auditing',i,flush=True)
        key=r['name'],r['seed'],r['method']
        q,traces[key]=analyze_one(p,H,r)
        table[key]=q;records.append(q)
    print("ranks",r0.cache_info(),"local exact",exact.cache_info())
    scalar=paired=0;deficit=[]
    for h in H:
        for t in S:
            X=lambda key:table[h,t,A[key]]
            for a in ('joint','random','main'):
                z='scalar-'+a
                end=min(X(a)['bases'],X(z)['bases'])
                obs=lambda key:[v for v in traces[h,t,A[key]]if v[0]<=end]
                assert obs(a)==obs(z),(h,t,a)
                scalar+=1
            r=X('joint')
            assert len({X(v)['initial']for v in A})==1
            for a in ('random','raw','inner','no-cut','random-no-cut','unrestricted-no-cut'):
                assert all(X(a)[k]==r[k]for k in('zone','inside','kernel','radius','inner_min','visits'))
            for v in ('no-cut','random-no-cut','unrestricted-no-cut'):
                u=X(v)
                if u['steps']!=(512 if u['closure'] else 0):deficit.append((h,t,v,kind(H[h])))
                assert u['tests']==u['full']==u['steps']*comb(u['k']+1,2)
            paired+=1
    print('scalar',scalar,'matched pairs',paired,'deficits',len(deficit),deficit[:3])
    write(label+'-runs',records)
    return H,S,table,deficit
def report(H,S,T,deficit):
    A=arms()
    C=[('wall','joint',v)for v in ('main','plain','raw','inner')]+[('prelim','no-cut',a+'-no-cut')for a in('random','unrestricted')]
    R=[('all',*t)for t in C[:2]]+[('near',*t)for t in C]
    E=[('joint',v)for v in ('short','full','exact','independent','random','unrestricted','small','large','long','single','unlock','no-cut')]
    E.extend([('inner','exact'),('inner','main'),('scalar-joint','scalar-main'),('scalar-joint','scalar-random')])
    groups={g:lambda x,g=g:kind(x)==g for g in ('near','close','rest')}
    groups.update({str(x):lambda v,x=x:v['params']['location']==x for x in locations})
    groups.update({g:lambda x,g=g:x['params']['block']==g for g in types})
    assert not [d for d in deficit if d[3]=='near'], 'incomplete work contrast'
    analyze(label,H,S,T,A,C,E,('wall','prelim','s05','s01'),('all','near'),groups=groups,
            resources=('setup','speed','bases_s'),requests=R)
    budget=[]
    for g,sel in {'all':lambda x:True,**groups}.items():
        for key,m in A.items():
            r=[T[h,s,m]for h in H if sel(H[h])for s in S];target=[v for v in r if v['target']!=None]
            def hits(key):return sum(u[key]<=u['target']for u in target)
            budget.append(dict(group=g,tag=key,N=len(r),active=sum(v['closure']>0 for v in r),targets=len(target),hits=hits('wall'),
              start=hits('initial'),inner=hits('inside'),hits_prelim=hits('prelim'),**{key:mean(v[key]for v in r)for key in('setup','inner_time','kernel','steps','full','calls','tests','wall','prelim')},
              exact=sum(v['complete']for v in r)))
    write(label+'-budget',budget)
if __name__=="__main__":report(*audit())

