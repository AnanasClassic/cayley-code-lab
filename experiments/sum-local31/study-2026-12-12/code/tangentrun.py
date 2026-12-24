from harrisplan import trial,name,json,Path
import os,sys
import panorun as p
from foldrun import go
def worker(h,m,s,t,rounds=0):
    a='hs_scalar'if m.startswith('z-')else 'harris'
    return go(h,m[2:]if m.startswith('z-')else m,s,t,rounds,a)
def replay(label):
    cases=p.inputs(label)
    ids=list({v['family']:v['id']for v in cases}.values())
    rank=int(os.environ.get('SLURM_PROCID',0));tasks=int(os.environ.get('SLURM_NTASKS',1))
    total=0
    for h in ids[rank::tasks]:
        def check(m,b='harris',q=37):
            nonlocal total
            events,c,w=go(h,m,91267284,0,q,b,True)
            p.l.verify(h,events);total+=1
            r=c.pop('record')
            info=[z[2:]for z in r if z[0]=='U']
            for v,(t,g,_)in zip(info,events):assert g==int(v[0])
            del c['chosen']
            return c,info,[t[1:]for t in events]
        base=check(name('log',8,2,3,18))
        assert base==check(trial(0))
        for a,t,c in [(30,0,100),(45,4,0),(68,0,70),(45,4,35),(68,4,100)]:
            m=trial(c,a,t,128,175).replace('-2048-','-23-')
            x=check(m)
            assert x==check(m,'hs_scalar')
        for plane in range(1,5):
            m=trial(70,68,4,256,135).replace('_70-','_70_'+str(plane)+'-')
            assert check(m)==check(m,'hs_scalar')
        y=check(trial(70,mode='top'))
        assert y==check(trial(70,mode='top'),'hs_scalar')
    print('Harris replay',rank,total,'OK',flush=True)
if __name__=="__main__":
    if len(sys.argv)>2:replay(sys.argv[1])
    else:
        label=sys.argv[1];b=json.load(open('results/'+label+'/plan.json'))['rounds']
        if b:os.environ["QUOTA_FULL"]="1"
        p.run=lambda h,m,s,t:worker(h,m,s,t,b)
        p.runall(label)

