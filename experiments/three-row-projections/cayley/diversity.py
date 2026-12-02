import json
import random
import statistics
import numpy as np
import torch
from beam_policy import BASE,RESULT,P,case_generator,Policy,one,Index
C=json.loads((BASE/'protocol.json').read_text())['diversity']
def diagnostic(ctx,sampled):
    cols=ctx[3];anchor=ctx[4]
    moves=[c for j,c in enumerate(cols) if j!=anchor]
    neighbors=[s^c for s in sampled for c in moves]
    packed=np.array([(s & ((1<<64)-1),s>>64) for s in neighbors],dtype=np.uint64)
    index=Index(cols,anchor)
    try:bounds=index.score(packed,0)[0].reshape(len(sampled),len(moves))
    finally:index.close()
    good=(bounds<=29)
    idx=np.flatnonzero(good.flatten())
    return dict(parents=int(good.any(axis=1).sum()),children=len({neighbors[i] for i in idx}),
                mean_pair_distance=statistics.mean((s^t).bit_count() for i,s in enumerate(sampled) for t in sampled[i+1:]))
def main():
    model=Policy();model.load_state_dict(torch.load(RESULT/'beam_policy.pt',weights_only=True))
    old={}
    for line in (RESULT/'beam_replication.jsonl').read_text().splitlines():
        r=json.loads(line);old.setdefault((r['seed'],r['anchor']),{})[r['method']]=r['word']
    with (RESULT/'diversity_diagnosis.jsonl').open('w') as stream:
        for ctx in case_generator(P['replication']['forms'],8):
            seed,a=ctx[0],ctx[4];out=old[seed,a]
            if bool(out['trained'])==bool(out['random']):continue
            for method in ('trained','random'):
                states=[];rng=torch.Generator().manual_seed(seed*211+a)
                rec,_=one(ctx,model,method,rng,states)
                assert rec['word']==out[method] and len(states)==32
                stream.write(json.dumps(dict(seed=seed,a=a,method=method,won=bool(rec['word']),
                    random_won=bool(out['random']),**diagnostic(ctx,states)))+'\n')
    with (RESULT/'diversity_test.jsonl').open('w') as stream:
        for ctx in case_generator(C['test_forms'],8):
            seed,a=ctx[0],ctx[4];order=random.Random(seed*7+a);saved={}
            for rep in range(-1,C['repeats']):
                methods=C['controls'].copy();order.shuffle(methods)
                for name in methods:
                    rec,_=one(ctx,model,name,torch.Generator().manual_seed(seed*211+a))
                    if rep<0:saved[name]=dict(rec,times=[])
                    else:
                        assert saved[name]['word']==rec['word']
                        saved[name]['times'].append(rec['ns'])
            for rec in saved.values():
                rec['ns']=statistics.median(rec['times'])
                stream.write(json.dumps(rec,separators=(',',':'))+'\n')
if __name__=='__main__':main()
