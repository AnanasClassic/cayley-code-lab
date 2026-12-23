from certarena import *
import random
def small(rng,idx,d):
    k=[8,10,12,14,16][idx%5];n=[31,32,63,64,65,123,128,129,160,192,256,257,339,421,522,738,924,972][idx%18]
    n=max(n,2*k+3);r=n-k
    h=[rng.getrandbits(k)|(1<<(k+i)) for i in range(r)]
    perm=rng.sample(range(n),n)
    raw=('\n'.join(''.join(str(v>>i&1)for i in perm)for v in h)+'\n').encode()
    file=P(d,f'q{idx}.txt');file.write_bytes(raw)
    G=[(1<<j)|sum(((x>>j)&1)<<(k+i)for i,x in enumerate(h))for j in range(k)]
    best=n;x=0
    for j in range(1,1<<k):
        x^=G[(j&-j).bit_length()-1];best=min(best,x.bit_count())
    meta=dict(n=n,k=k,r=r,id='qa'+str(idx),sha256=digest(raw))
    return file,meta,best
def checkmw(b,modes,rank=0,nt=1):
    r=random.Random(599904)
    with tempfile.TemporaryDirectory()as d:
        for i in range(36):
            p,h,dist=small(r,i,d)
            if i%nt!=rank:continue
            for m in modes:
                u=one(p,h,m,b,15.,178,None)
                if u['term']!='proved' or u['upper']!=dist or m=='GUAVA-MW' and u['weight']!=dist:
                    raise ValueError((p,h,m,u,dist))
            print('match',i,h['n'],h['k'],dist,len(modes),flush=True)
def qa(b):
    h={x['id']:x for x in json.load(open('common48.json'))}
    print('SCIP',preparepy(),flush=True)
    spec=json.load(open('results/common48/plan.json'))['methods']['local']
    nt=int(os.environ.get("SLURM_NTASKS",1));rank=int(os.environ.get('SLURM_PROCID',0))
    checkmw(b,['GUAVA-MW','GUAVA-stock','BZ5','BZ-vector'],rank,nt)
    for i in ['CT_5','CT_6','CT_7','CT_12','CT_21','CT_23','CT_29','CT_31'][rank::nt]:
        p=P('ghcheck/H',i+'.txt')
        if not p.exists():continue
        r=next(row for row in json.load(open('web171.json'))if row['id']==i)
        dist=next(row['reference']for row in json.load(open("ghcheck/benchmarks.json"))if row['id']==i)
        qp.market(p,p.read_bytes())
        for m in ['MIP-SCIP','CLISAT','m4riCC','peel']:
            y=one(p,r,m,b,6.,1234,None)
            print('verify',i,m,y['term'],y['weight'],y['lower'],y['upper'],dist,flush=True)
            if y['proof_time']is not None:assert y['weight']==y['upper']==dist,(m,y)
            if r['n']<=14:assert y['term']=='proved',(m,y)
    ids=['common480000','common481602','common483101','common484601','common481403','common481800','common484100','common482100']
    for i in ids[rank::nt]:
        r=h[i];p=P('inputs',i+'.txt');qp.market(p,p.read_bytes())
        for m in ['GUAVA-MW','BZ5','BZ-vector','m4riCC','MIP-SCIP','CLISAT','local','peel','GEStim','CCStim','UEStim']:
            s=4.5 if m in ('CLISAT','MIP-SCIP')else 1.5 if m in qp.STIM else 1.8
            y=one(p,r,m,b,s,81000187,spec)
            print('test',i,m,y['term'],y['weight'],y['lower'],y['upper'],round(y['wall'],2),y['counts'].get('rc'),str(y['counts'].get('brief','')[-85:]).replace('\n','|')if m in ('m4riCC','CLISAT')or y['term']=='solver_exit'else '',flush=True)
            assert y['term']!='solver_exit',(i,m,y)
if __name__=="__main__":
    if len(sys.argv)>1 and sys.argv[1]=='mw':checkmw(P('build/mwtest'),['GUAVA-MW'])
    else:qa(P(os.environ['BINDIR']))

