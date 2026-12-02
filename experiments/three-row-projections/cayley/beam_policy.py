"""REINFORCE selects distinct successors of the current CayleyPy beam."""
import json
import random
import time
import numpy as np
import torch
from experiment import RESULT,CFG,BASE,form,make_graph,Index,encode,packed,Finished,Predictor,BeamSearchAlgorithm
P=json.loads((BASE/'protocol.json').read_text())['beam_policy']

class Policy(torch.nn.Module):
    def __init__(self):
        super().__init__()
        # Complete bound, projected bound, Hamming weight, and their nonlinear interaction.
        self.net=torch.nn.Sequential(torch.nn.Linear(4,16),torch.nn.Tanh(),torch.nn.Linear(16,1))
        torch.nn.init.zeros_(self.net[-1].weight);torch.nn.init.zeros_(self.net[-1].bias)
    def forward(self,f):
        return -f[:,0]*3.0+self.net(f).squeeze(1)
def case_generator(interval,size,epoch=0):
    for seed in range(interval[0],interval[1]+1):
        rows,perm,cols=form(seed)
        for a in random.Random(seed*17+epoch).sample(range(100,200),size):
            graph,moves=make_graph(cols,a)
            yield (seed,rows,perm,cols,a,graph,moves)

def one(data,policy,mode,rng,first_layer=None):
    seed,rows,perm,cols,a,graph,moves=data
    start=time.perf_counter_ns();index=Index(cols,a)
    state=encode(cols[a]);hashes=[graph.hasher.make_hashes(graph.encode_states(state))]
    move_number={j:k for k,j in enumerate(moves)}
    logprobs=[];checks=0;layers=0
    def score(states):
        nonlocal checks,layers
        layers+=1;p=packed(states)
        b,j,wt,n=index.score(p,0)
        checks+=n
        best=int(np.argmin(b));col=int(j[best])
        if int(b[best])+layers<=31:
            s=int(p[best,0])|(int(p[best,1])<<64)
            pref=graph.restore_path(hashes,states[best]);suf=[]
            if col!=-1:s^=cols[100+col];suf.append(100+col)
            suf.extend(i for i in range(100) if (s>>i)&1)
            raise Finished(pref+[move_number[i] for i in suf])
        if mode=='random':ranks=torch.rand(len(p),generator=rng)
        elif mode=='p0':ranks=torch.from_numpy(b.astype(np.int32))
        else:
            bp,_,_,n=index.score(p,1);checks+=n
            vals=np.stack([(b-32)/4,(bp-32)/4,(wt-40)/8,(bp-b)/4],axis=1).astype(np.float32)
            x=torch.from_numpy(vals)
            # CayleyPy may use no_grad in its entry points; learn only the policy.
            with torch.set_grad_enabled(mode=='train'):
                logits=policy(x)
                if mode=='train' and layers<3:
                    # Gumbel top-k samples an ordered Plackett-Luce list without replacement.
                    u=torch.rand(len(p),generator=rng).clamp(1e-7,1-1e-7)
                    ranks=-(logits.detach()-torch.log(-torch.log(u)))
                    selected=torch.argsort(ranks)[:32]
                    # Last denominator after each previous choice is removed; logsumexp
                    # over remaining states is numerically stable.
                    mask=torch.zeros(len(p),dtype=torch.bool)
                    terms=[]
                    for idx in selected.tolist():
                        terms.append(logits[idx]-torch.logsumexp(logits.masked_fill(mask,-torch.inf),0))
                        mask=mask.clone();mask[idx]=True
                    logprobs.append(torch.stack(terms).sum())
                else:
                    ranks=-logits.detach()
                    if mode=='mixed':
                        order=torch.argsort(ranks)
                        rest=order[16:]
                        sample=rest[torch.randperm(len(rest),generator=rng)[:16]]
                        keep=torch.cat((order[:16],sample))
                        ranks=torch.full_like(ranks,float(len(p)))
                        ranks[keep]=torch.arange(32,dtype=ranks.dtype)
        keep=torch.argsort(ranks)[:32]
        if first_layer is not None and layers==1:
            first_layer.extend(int(p[i,0])|(int(p[i,1])<<64) for i in keep.tolist())
        hashes.append(graph.hasher.make_hashes(graph.encode_states(states[keep])))
        return ranks
    try:
        try:
            ans=BeamSearchAlgorithm(graph).search(start_state=state,predictor=Predictor(graph,score),
                beam_width=32,max_steps=3,return_path=True)
            indices=ans.path if ans.path_found else None
        except Finished as hit:indices=hit.indices
    finally:index.close()
    word=None
    if indices is not None:
        mask=1<<perm[a];s=cols[a]
        for k in indices:
            j=moves[k];assert j!=a
            mask^=1<<perm[j];s^=cols[j]
        assert s==0 and len(indices)<=31 and mask.bit_count()==32 and mask>>perm[a]&1
        assert not any((row&mask).bit_count()%2 for row in rows)
        word=f'{mask:050x}'
    return dict(seed=seed,anchor=a,method=mode,word=word,ns=time.perf_counter_ns()-start,
                checks=checks,layers=layers,decisions=len(logprobs)),logprobs

def evaluate(interval,size,model,names,stream):
    totals={n:0 for n in names}
    for ctx in case_generator(interval,size):
        seed,_,_,_,a,_,_=ctx
        methods=names.copy();random.Random(seed*7+a).shuffle(methods)
        for name in methods:
            g=torch.Generator().manual_seed(seed*211+a)
            r,_=one(ctx,model,name,g);totals[name]+=int(bool(r['word']))
            stream.write(json.dumps(r,separators=(',',':'))+'\n')
    return totals

def main():
    torch.manual_seed(P['seed'])
    model=Policy();optimizer=torch.optim.Adam(model.parameters(),lr=P['lr'])
    baseline=0.5;best_count=-1
    generator=torch.Generator().manual_seed(P['seed']+1)
    with (RESULT/'beam_train.jsonl').open('w') as stream:
        for epoch in range(P['epochs']):
            for ctx in case_generator(P['train'],P['train_anchors'],epoch):
                rec,logprobs=one(ctx,model,'train',generator)
                stream.write(json.dumps(rec,separators=(',',':'))+'\n')
                if not logprobs:continue
                reward=float(bool(rec['word']))
                loss=-(reward-baseline)*torch.stack(logprobs).sum()/32.
                optimizer.zero_grad();loss.backward();torch.nn.utils.clip_grad_norm_(model.parameters(),1.)
                optimizer.step();baseline=.95*baseline+.05*reward
            with (RESULT/f'beam_val_{epoch}.jsonl').open('w') as out:
                counts=evaluate(P['validation'],8,model,['trained'],out)
            if counts['trained']>best_count:
                best_count=counts['trained']
                torch.save(model.state_dict(),RESULT/'beam_policy.pt')
                (RESULT/'beam_chosen.json').write_text(json.dumps({'epoch':epoch+1,'validation':best_count}))
    model.load_state_dict(torch.load(RESULT/'beam_policy.pt',weights_only=True))
    with (RESULT/'beam_test.jsonl').open('w') as out:
        print(evaluate(P['test'],8,model,['trained','p0','random'],out),flush=True)
def replicate():
    import statistics
    torch.manual_seed(P['seed'])
    initial=Policy()
    learned=Policy();learned.load_state_dict(torch.load(RESULT/'beam_policy.pt',weights_only=True))
    cfg=P['replication']
    with (RESULT/'beam_replication.jsonl').open('w') as stream:
        for ctx in case_generator(cfg['forms'],cfg['anchors_per_form']):
            seed,_,_,_,a,_,_=ctx
            order=random.Random(seed*7+a);measurements={}
            for rep in range(-1,cfg['repeats']):
                methods=['trained','initial','p0','random'];order.shuffle(methods)
                for name in methods:
                    rng=torch.Generator().manual_seed(seed*211+a)
                    rec,_=one(ctx,initial if name=='initial' else learned,name,rng)
                    if rep<0:measurements[name]=dict(rec,times=[])
                    else:
                        stored=measurements[name]
                        assert stored['word']==rec['word'] and stored['checks']==rec['checks']
                        stored['times'].append(rec['ns'])
            for rec in measurements.values():
                rec['ns']=statistics.median(rec['times'])
                stream.write(json.dumps(rec,separators=(',',':'))+'\n')
if __name__=='__main__':
    import sys
    if '--replicate' in sys.argv:replicate()
    else:main()
