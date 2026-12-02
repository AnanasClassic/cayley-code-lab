"""Follow-up on the complementary 68 anchors. All four policies use the same search."""
from bench import *
@torch.inference_mode()
def run():
    h,cols,perm=matrix()
    net=model();net.load_state_dict(torch.load(ROOT/'pilgrim.pt',weights_only=True));net.eval()
    seen={q['anchor'] for q in read_queries()}
    anchors=sorted(set(range(100,200))-seen)
    order=random.Random(920615);order.shuffle(anchors)
    with (ROOT/'results/ties.jsonl').open('w',buffering=1) as f:
        for index,a in enumerate(anchors):
            g,moves=graph_for(cols,a);alg=BeamSearchAlgorithm(g)
            context=torch.tensor([((a-100)>>j)&1 for j in range(7)])
            def neural(x):
                return net(torch.cat([x[:,::2],context.expand(len(x),-1)],dim=1))
            def neural_tie(x):
                # atan is monotone. Strictly less than one unit between any two tie values.
                return x[:,::2].sum(1).double()+neural(x).double().atan()/4.
            # Seeded state hash, independent of the graph's built-in tie ordering.
            rng=random.Random(829451+a)
            keys=torch.tensor([rng.randrange(1<<44) for _ in range(100)],dtype=torch.int64)
            def random_tie(x):
                s=x[:,::2];v=(s*keys).sum(1).remainder(1<<44)
                return s.sum(1).double()+v.double()/(1<<45)
            pred={name:Predictor(g,scorer) for name,scorer in [('hamming','hamming'),('pilgrim',neural),
                    ('hamming_pilgrim',neural_tie),('hamming_random',random_tie)]}
            x=encode(cols[a]);jobs=list(pred);order.shuffle(jobs)
            for name in jobs:alg.search(start_state=x,predictor=pred[name],beam_width=32,max_steps=1)
            for name in jobs:
                tic=time.perf_counter_ns()
                res=alg.search(start_state=x,predictor=pred[name],beam_width=32,max_steps=31,return_path=True)
                ns=time.perf_counter_ns()-tic
                word=check(res.path,cols[a],moves,h,cols,perm,a,1<<perm[a])
                if word:assert int(word,16).bit_count()==32
                print(json.dumps(dict(anchor=a,method=name,ns=ns,word=word,path=res.path)),file=f)
            if index%16==15:print('follow-up anchors completed',index+1,flush=True)
if __name__=='__main__':run()
