from tileholdplan import arms,select,Path,DENSE
from tilestats import data,load,write,weight,comb
from mirrorstats import data as reflect
from blendtune import grades
from pairpanel import analyze
label='tilehold'
def ref(p,H,r):
    h=r['name'];c=r['counts'];T=c['record']
    k=H[h]['k'];t=p['seconds'];b=c['bases'];secs=r['wall']
    a2,a3,a4,final=grades(H,r)
    base,fast,full,tm=next(z[2:]for z in T if z[:2]==['F','goals'])
    assert float(tm)==t and int(fast)==400000000 and int(full)==200000+comb(k+1,2)
    assert b>=int(base)and c['quick']>=int(fast)and c['checks']>=int(full)
    return dict(name=h,family=H[h]['family'],n=H[h]['n'],k=k,seed=r['seed'],method=r['method'],job=r['job'],cpu=r['cpu'],
                wall=weight(r,t),s1=weight(r,1.),s01=weight(r,.1),speed=c['quick']/secs,calls=c['checks']/secs,
                bases_s=b/secs,g2=a2,g3=a3,g4=a4,elapsed=secs)
def audit():
    p,H,M,S,rows=load(label);A=arms()
    assert len(rows)==len(set(A.values()))*900 and len(H)==300 and len(S)==3 and set(M)==set(A.values())
    assert set(v['family']for v in H.values())==set(DENSE)and p['seconds']==3
    table={};traces={};records=[]
    for v in rows:
        h,s,m=v['name'],v['seed'],v['method']
        if m.startswith('b-'):q=ref(p,H,v)
        elif m.startswith('y-'):q=reflect(H,v,p)[0]
        else:
            q,traces[h,s,m]=data(H,v,p)
            b,hist=traces[h,s,m]
            assert hist[-1][3]==v['events'][-1][1]
            q['last_wall']=int([z for z,e in zip(hist,v['events'])if e[0]<=p['seconds']][-1][-1]>0)
        table[h,s,m]=q;records.append(q)
    scalar=paired=top=0
    for m in M:
        if m[0]!='z':continue
        for h in H:
            for t in S:
                end1,r=traces[h,t,m];end2,w=traces[h,t,'j'+m[1:]]
                cap=min(end1,end2)
                assert [z for z in r if z[0]<=cap]==[z for z in w if z[0]<=cap]
                scalar+=1
    for h in H:
        for t in S:
            X=lambda key:table[h,t,A[key]]
            for a in ('one','two','three','four','multi','selection'):
                x=X(a);y=X(a+'-off')
                assert all(x[k]==y[k]for k in('M','Q','B','scheme','margin','minimum','tau'))
                if x['use']==2:
                    assert x['probes']<=y['probes']and x['bases']<=y['bases']
                paired+=1
            for a in ('one','multi','selection'):
                x=X(a+'-top');y=X(a+'-none')
                assert all(x[k]==y[k]for k in('M','Q','B','scheme','margin','minimum','tau'))
                assert x['use']==3 and y['use']==4 and x['bases']==x['match']and y['bases']==y['match']
                top+=1
    print('scalar paths',scalar,'matched pairs including aliases',paired,'matched top pairs',top)
    write(label+'-runs',records)
    return H,S,table
def report(H,S,T):
    A=arms();print('winners',select())
    C=[('match','one-top','one-none'),('match','multi-top','multi-none'),
       ('probes','selection','selection-off'),('checks','selection','selection-off'),
       ('wall','selection','base'),('wall','selection','direct'),('wall','selection','mirror'),('wall','two','one')]
    E=[(tag,tag+'-off') for tag in ('one','two','three','four','multi')]+[(a,'base')for a in('one','two','three','four','multi')]
    E.extend([('multi','one'),('selection','one'),('selection','multi'),('selection','near'),
              ('selection-top','selection-none'),('scalar-multi','scalar-one'),('scalar-selection','scalar-base'),
              ('scalar-multi','scalar-multi-off'),('one','direct'),('one','mirror')])
    for tag in ('one','multi','selection'):
        E.extend([(tag,tag+'-s1'),(tag,tag+'-s4'),(tag,tag+'-all')])
    E=[(a,b)for a,b in E if A[a]!=A[b]]
    def use(tag,metric):
        m=A[tag];q=(m[0]in'jz')
        top=q and int(m.split('-')[2])in(3,4)
        if metric=='match':return q and top
        return metric not in('probes','checks','bases')or(q and not top)
    analyze(label,H,S,T,A,C,E,('wall','probes','checks','bases','match','s1','s01'),eligible=use)
if __name__=='__main__':report(*audit())
