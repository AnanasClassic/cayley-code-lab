import csv,json,random,time,sys
import torch
from common import *
from train import model
from cayleypy import CayleyGraphDef,CayleyGraph,Predictor
from cayleypy.algo import BeamSearchAlgorithm
torch.set_num_threads(2)
torch.use_deterministic_algorithms(True)

def encode(s):
    return [v for bit in bits(s) for v in (bit,1-bit)]

def graph_for(cols,a):
    moves=[i for i in range(200) if i!=a]
    perms=[[j ^ ((cols[i]>>(j//2))&1) for j in range(200)] for i in moves]
    gd=CayleyGraphDef.create(perms,central_state=encode(0),name=f'QR200-anchor-{a}')
    graph=CayleyGraph(gd,device='cpu',random_seed=2741,bit_encoding_width=None)
    # Check every legal generator against its binary syndrome action.
    states=graph.get_neighbors_decoded(torch.tensor([encode(cols[a])]))
    expected=torch.tensor([encode(cols[a]^cols[i]) for i in moves])
    assert torch.equal(states,expected)
    return graph,moves

def check(path,start,moves,h,cols,perm,anchor,initial_mask):
    mask=initial_mask
    if path is None:return None
    ids=[moves[k] for k in path]
    assert anchor not in ids and xor_indices(cols,ids)==start
    for i in ids:mask^=1<<perm[i]
    assert mask>>perm[anchor]&1 and all((mask&r).bit_count()%2==0 for r in h)
    return f'{mask:050x}'

@torch.inference_mode()
def run():
    h,cols,perm=matrix();qs=read_queries()
    net=model();net.load_state_dict(torch.load(ROOT/'pilgrim.pt',weights_only=True));net.eval()
    rng=random.Random(4719)
    with (ROOT/'results/search.jsonl').open('w',buffering=1) as log:
        for index,q in enumerate(qs):
            a=q['anchor'];g,moves=graph_for(cols,a);alg=BeamSearchAlgorithm(g)
            context=torch.tensor([(a-100)>>j&1 for j in range(7)])
            def neural(x):
                return net(torch.cat([x[:,::2],context.expand(len(x),-1)],dim=1))
            pred={'hamming':Predictor(g,'hamming'),'pilgrim':Predictor(g,neural)}
            # Warm the two predictors and graph search before timing.
            for score in pred.values():
                alg.search(start_state=encode(cols[a]),predictor=score,beam_width=32,max_steps=1)
            jobs=[(m,d) for m in pred for d in (31,8,4,1)]
            rng.shuffle(jobs)
            for name,d in jobs:
                route=q['route']
                start=cols[a] if d==31 else xor_indices(cols,route[-d:])
                prefix=[] if d==31 else route[:-d]
                mask=(1<<perm[a])^sum(1<<perm[i] for i in prefix)
                x=encode(start);tic=time.perf_counter_ns()
                res=alg.search(start_state=x,predictor=pred[name],beam_width=32,max_steps=d,return_path=True)
                ns=time.perf_counter_ns()-tic
                word=check(res.path,start,moves,h,cols,perm,a,mask)
                if word:assert int(word,16).bit_count()==32
                print(json.dumps(dict(anchor=a,method=name,remaining=d,ns=ns,word=word,path=res.path,scores=res.debug_scores)),file=log)
            if index%8==7:print('paired anchors completed',index+1,flush=True)
    # Integration control. Use one known 31-move route as an oracle only here.
    q=qs[0];a=q['anchor'];g,moves=graph_for(cols,a);alg=BeamSearchAlgorithm(g)
    route=q['route'];path_states=[cols[a]]
    for i in route:path_states.append(path_states[-1]^cols[i])
    assert path_states[-1]==0
    route_bits=torch.tensor([bits(s) for s in path_states])
    def oracle(x):
        eq=(x[:,None,::2]==route_bits[None,:,:]).all(dim=2)
        return torch.where(eq,torch.arange(31,-1,-1),100).min(dim=1).values
    res=alg.search(start_state=encode(cols[a]),predictor=Predictor(g,oracle),beam_width=1,max_steps=31,return_path=True)
    word=check(res.path,cols[a],moves,h,cols,perm,a,1<<perm[a])
    assert word==q['witness'] and len(res.path)==31
    (ROOT/'results/positive_control.json').write_text(json.dumps(dict(anchor=a,word=word,path=res.path))+'\n')
if __name__=='__main__':run()
