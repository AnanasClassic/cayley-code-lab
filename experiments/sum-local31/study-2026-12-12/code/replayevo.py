"""Trace external permutations and reproduce the fitness of each child in C++."""
from pathlib import Path
import numpy as np
import sys,os,subprocess,json,time,random,hashlib
import qdist_core as q
def replay(p,m,seed,groups,size,exe):
    # The generation budget belongs to the test. The equal-time comparison
    # uses the standard 100 groups of 100 individuals, 10 offspring per parent.
    trials=groups*size
    H=np.array([list(r) for r in p.read_bytes().splitlines()],dtype=np.uint8)-48
    n=H.shape[1];old=q.permMinRowsK;dist=q.distGeneticMutateBatch
    data=[str(groups)]
    expected=[];parents={};previous={};index=0
    def fun(z,L,tB,ix):
        nonlocal index
        if index%size==0:data.append(str(size))
        par=parents.pop(id(ix),-1)
        if index>=size:assert 0<=par<size
        previous[id(ix)]=index%size
        data.append(str(par)+' '+' '.join(str(int(x))for x in ix))
        w,mins,weights,piv=old(z,L,tB,ix)
        expected.append([int(w),int(sum(weights)),*map(int,piv),*map(int,weights),*map(int,np.flatnonzero(mins[0]))])
        index+=1
        return w,mins,weights,piv
    def mutate(ix,*a,**kw):
        g=dist(ix,*a,**kw)
        for v in g:parents[id(v)]=previous[id(ix)]
        return g
    q.permMinRowsK=fun;q.distGeneticMutateBatch=mutate
    try:
        v=q.QDistEvol(H,None,params=dict(method=m,genCount=groups,iterCount=trials,offspring=10,sMut=.2,pMutScale=50,swapPivot=1,tabuLength=0,GF4blockRep=2,regroupPerm=1),seed=seed)
    finally:q.permMinRowsK=old;q.distGeneticMutateBatch=dist
    assert len(expected)==trials and not parents
    proc=subprocess.run([str(exe),str(p),'replay'],input='\n'.join(data)+'\n',text=True,capture_output=True)
    if proc.returncode:raise ValueError((p,m,proc.returncode,proc.stderr))
    lines=proc.stdout.splitlines();assert len(lines)==trials
    for j,(s,a)in enumerate(zip(lines,expected)):
        x=s.split();assert x[0]=='R'
        got=list(map(int,x[1:]))
        if got!=a:raise ValueError((p,m,j,len(got),len(a),[(u,l,z)for u,(l,z)in enumerate(zip(got,a))if l!=z][:6]))
    return dict(name=p.stem,method=m,seed=seed,n=n,groups=groups,size=size,checked=trials,weight=int(v[0]),trace=hashlib.sha256(proc.stdout.encode()).hexdigest())
def suite(exe):
    rank=int(os.environ.get('SLURM_PROCID',0));nt=int(os.environ.get('SLURM_NTASKS',1))
    inputs=['CT_5','CT_21','CT_63','CT_65','CT_100','CT_128','H-102','BZ_21','AJ_95']
    tests=[(Path('ghcheck/H',i+'.txt'),(100 if i=='CT_21'else 5))for i in inputs if Path('ghcheck/H',i+'.txt').is_file()]
    H=json.load(open('common48.json'))
    tests.extend((Path('inputs',a['id']+'.txt'),3)for a in H if a['rep']==0 or a['id']in ('common484601','common481602'))
    for i,(p,L)in list(enumerate(tests))[rank::nt]:
        for m,g,count in [('QDistRndMW',1,100),('QDistEvol',L,100)]:
            v=replay(p,m,7263803+i,g,count,exe)
            print('QA',json.dumps(v,separators=(',',':')),flush=True)
if __name__=="__main__":suite(Path(sys.argv[1]if len(sys.argv)>1 else 'build/permevo'))
