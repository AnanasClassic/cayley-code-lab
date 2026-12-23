from rebuildcases import *
import os
def run():
    label='rebuildhold'
    A=json.load(open(label+'.json'))
    rank=int(os.environ.get('SLURM_PROCID',0));tasks=int(os.environ.get('SLURM_NTASKS',1))
    for ix in range(rank,len(A),tasks):
        data=A[ix];p=data['params'];J,L,z,seed=p['J'],p['L'],p['z'],p['source'];g=data['family']
        n=z*L;rows=example(J,L,z,g,seed);before=len(rows)
        if p['deleted']:
            rng=Random(seed+372801)
            droplist=set(rng.sample(range(before),p['deleted']))
            rows=[x for c,x in enumerate(rows)if c not in droplist]
        v=present(label,ix,n,rows,g,p['extra'],seed+128614,J=J,L=L,z=z,pct=p['pct'],source=seed,
                     cut=p['cut'],deleted=before-len(rows),shape=p['shape'],mix=p['mix'])
        assert data==v,(data['id'],v['sha256'],data['sha256'])
    print('inputs checked',rank,len(A[rank::tasks]),flush=True)
if __name__=="__main__":run()
