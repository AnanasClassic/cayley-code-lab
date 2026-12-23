from pathlib import Path
import random,math,csv,json,sys,itertools,hashlib
import itemcover as cv,parityjoin as j,clockcases as c

CAP=300000
def cases():
    seed=82072650
    for p,B,(s,l),i in itertools.product((4,6,8),(40,60),((3,0),(2,1),(0,3)),range(12)):
        seed+=1
        yield seed,p,B,s*B//5,l*B//5
def run_one(case):
    seed,p,B,s,L=case
    n,H,blocks,T=c.make(*case)
    stages=list(itertools.product(('guided','random','reverse'),('ordered','half','auto')))
    random.Random(seed+5371707).shuffle(stages)
    answer=[];times=[]
    for strategy,join in stages:
        params=dict(rank=8,limit=CAP,maximum=12,strategy=strategy,seed=seed+119055551)
        if join=='half':z=j.solve(n,H,**params)
        else:z=cv.solve(n,H,join=join,**params)
        common=dict(seed=seed,strategy=strategy,join=join)
        times.append(dict(**common,setup=z['setup'],seconds=z['seconds']))
        y={i-1 for i in z['support']}
        assert len(y)==z['weight']>0 and min(y)>=0 and max(y)<n
        assert all(not sum(i in y for i in v)%2 for v in H)
        assert 1<=z['lower']<=z['weight']<=z['row_bound']
        assert z['listed']<=CAP and z['stored']<=z['listed']
        assert z['exact']==(z['lower']==len(y))
        info=dict(**common,n=n,p=p,B=B,s=s,L=L,k=z['k'],groups=z['groups'],additional=z['additional'],first=z['row_bound'],
          lower=z['lower'],weight=z['weight'],exact=int(z['exact']),listed=z['listed'],stored=z['stored'],support=' '.join(map(str,z['support'])),
          stages=json.dumps(z['layers']if join!='half'else z['exclusions'],separators=(',',':')))
        answer.append(info)
    assert max(r['lower']for r in answer)<=min(r['weight']for r in answer)
    assert len({r['first']for r in answer})==1
    return answer,times
def run(out,tlog):
    z=[];t=[]
    for i,case in enumerate(cases()):
        a,b=run_one(case)
        z+=a;t+=b
        if (i+1)%6==0:
            print(i+1,case,sum(r['listed']for r in a),flush=True)
            c.write(z,out);c.write(t,tlog)
    assert len(z)==1944
if __name__=='__main__':run(*sys.argv[1:])
