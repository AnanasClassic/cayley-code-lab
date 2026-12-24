from pjoinbase import analyze_one,Counter,load,write,analyze,r0,exact,mean
from pjoinholdplan import arms,kind
from pjoincases import locations,types
label='pjoinhold'
def audit():
    p,H,M,S,rows=load(label);A=arms()
    assert len(rows)==len(set(A.values()))*1080 and len(H)==360 and len(S)==3 and set(M)==set(A.values())
    assert Counter(v['family']for v in H.values())==Counter({a+'-'+str(q):8 for a in types for q in locations})and p['seconds']==2.
    table={};traces={};records=[]
    for i,r in enumerate(rows):
        if i%5000==0:print('auditing',i,flush=True)
        key=r['name'],r['seed'],r['method']
        q,traces[key]=analyze_one(p,H,r)
        q['group']=kind(H[r['name']]);table[key]=q;records.append(q)
    print("ranks",r0.cache_info(),"local exact",exact.cache_info())
    scalar=paired=both=0;deficit=[]
    for h in H:
        for t in S:
            X=lambda key:table[h,t,A[key]]
            for a in ('four','two','top','fast4'):
                z='scalar-'+a
                pre=lambda key:[v for v in traces[h,t,A[key]]if v[0]==0]
                x,y=pre(a),pre(z)
                assert x[:len(y)]==y[:len(x)],(h,t,a)
                if X(a)['completed']and X(z)['completed']:
                    end=min(X(a)['bases'],X(z)['bases'])
                    obs=lambda key:[v for v in traces[h,t,A[key]]if v[0]<=end]
                    assert obs(a)==obs(z),(h,t,a)
                    for key in ('views','prefix','tests','asked','passed','trades','filled','missed'):
                        assert X(a)[key]==X(z)[key]
                    both+=1
                scalar+=1
            r=X('top')
            assert len({X(v)['initial']for v in A})==1
            for v in ('top','random','full'):
                u=X(v)
                if not u['closure'] or not u['completed']:
                    deficit.append((h,t,v,kind(H[h])));continue
                assert all(u[k]==r[k]for k in('zone','inside','kernel','radius','inner_min','visits'))
                assert u['steps']==512 and u['asked']==u['full']==u['passed'] and u['tests']==8*u['asked']
                if r['completed']:
                    assert all(u[k]==r[k]for k in ('asked','pushed','full','prefix','tests'))
            paired+=1
    print('scalar',scalar,'complete both',both,'matched pairs',paired,'deficits',len(deficit),deficit[:3])
    write(label+'-runs',records)
    return H,S,table,deficit
def report(H,S,T,deficit):
    A=arms()
    C=[('wall','four',v)for v in ('two','earlier','inner')]+[('wall','budget4','budget2')]+[('prelim','top',a) for a in ('random','full')]+[('wall','four',v)for v in ('joint','main','plain')]
    R=[('all',*t)for t in C[:1]+C[6:]]+[('near',*t)for t in C[:6]]
    E=[('four',v)for v in ('mix','fast4','raw','tuned2','budget4','top')]+[('two','inner'),('budget2','two'),('scalar-four','scalar-two'),('scalar-four','four')]
    groups={g:lambda x,g=g:kind(x)==g for g in ('near','close','rest')}
    groups.update({str(x):lambda v,x=x:v['params']['location']==x for x in locations})
    groups.update({g:lambda x,g=g:x['params']['block']==g for g in types})
    for g,b in [('thick',lambda t:t>=72),('thin',lambda t:0<t<72),('singular',lambda t:t==0)]:
        pick=lambda x,b=b: b(T[x['id'],S[0],A['inner']]['parities'])
        for name,f in [(g,pick),('near-'+g,lambda x,pick=pick:pick(x)and kind(x)=='near')]:
            if any(f(u) for u in H.values()):groups[name]=f
    if any(d[3]=='near'for d in deficit):
        print('INCOMPLETE WORK. No claim for fixed quota. Two primary p values must be set to 1.')
        R=[r for r in R if r[1]!='prelim']
    primary=analyze(label,H,S,T,A,C,E,('wall','prelim','s05','s01'),('all','near'),groups=groups,
            resources=('setup','speed','bases_s'),requests=R)
    if len(primary)!=10:
        mx=0.
        for j,r in enumerate(sorted(primary,key=lambda t:t['p_sign'])):
            mx=max(mx,min(1.,(10-j)*r['p_sign']));r['p_holm']=mx
        write(label+'-primary',primary)
    budget=[]
    for g,sel in {'all':lambda x:True,**groups}.items():
        for key,m in A.items():
            r=[T[h,s,m]for h in H if sel(H[h])for s in S];target=[v for v in r if v['target']!=None]
            def hits(key):return sum(u[key]<=u['target']for u in target)
            budget.append(dict(group=g,tag=key,N=len(r),active=sum(v['closure']>0 for v in r),targets=len(target),hits=hits('wall'),
              start=hits('initial'),inner=hits('inside'),hits_prelim=hits('prelim'),**{key:mean(v[key]for v in r)for key in('setup','inner_time','kernel','steps','full','calls','tests','wall','prelim','filled','trades','asked','missed','completed')},
              exact=sum(v['complete']for v in r)))
    write(label+'-budget',budget)
if __name__=="__main__":report(*audit())
