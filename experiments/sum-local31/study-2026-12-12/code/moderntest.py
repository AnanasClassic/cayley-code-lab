"""Falsification on independent tiny matrices plus timing and transport checks."""
from modern import *
import random
from genmatrix import generator
def brute(raw,h):
    g=[int(s,2)for s in generator(raw,h)];assert 0<len(g)<=18
    w=h['n']+1;x=0
    for i in range(1,1<<len(g)):
        x^=g[(i&-i).bit_length()-1];w=min(w,x.bit_count())
    assert w>0
    return w
def qa(folder):
    rank=int(os.environ.get("SLURM_PROCID",0));nt=int(os.environ.get("SLURM_NTASKS",1))
    D={h['id']:h for h in json.load(open('common48.json'))}
    r=random.Random(92071039)
    with tempfile.TemporaryDirectory()as d:
        for i in range(24):
            k=[4,8,12,16][i%4];n=k+[4,12,16,19,21,24][i//4]
            perm=r.sample(range(n),n)
            rows=[r.getrandbits(k)|(1<<(k+j))for j in range(n-k)]
            if i in (0,10,20):rows=[x&~1 for x in rows]
            elif i in (3,12):rows=[(x&~2)|((x&1)<<1) for x in rows]
            if i%nt!=rank:continue
            raw=('\n'.join(''.join(str((v>>j)&1)for j in perm)for v in rows)+'\n').encode()
            p=P(d,'q'+str(i)+'.txt');p.write_bytes(raw)
            h=dict(id='T'+str(i),sha256=digest(raw),n=n,k=k,r=n-k)
            w=brute(raw,h);qp.market(p,raw)
            for m in PROOFS:
                y=one(p,h,m,folder,10.,93001,None)
                if y['proof_time']is None or y['lower']!=w or m in ('QEDist','TropiDist')and y['weight']!=w:
                    raise RuntimeError((m,i,n,k,w,str(y)[:750]))
            print('match',i,n,k,w,flush=True)
    if len(sys.argv)>1 and sys.argv[1]=='small':return
    ids=['common480000','common481602','common483101','common484601','common481403','common481800','common484100','common482100']
    for i in ids[rank::nt]:
        p=P('inputs',i+'.txt');h=D[i];qp.market(p,p.read_bytes())
        for m in PROOFS:
            v=one(p,h,m,folder,5. if m=='TropiDist'else 2.,92831,None)
            print('test',i,m,v['term'],v['weight'],v['lower'],v['upper'],round(v['wall'],2),v['counts']['rc'],str(v['counts'].get('stop',''))[:125],flush=True)
            assert v['term']!='solver_exit',v['counts']
if __name__=="__main__":qa(P(os.environ.get('BINDIR','build')))
