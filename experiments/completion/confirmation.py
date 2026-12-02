"""Exploratory confirmation on new systematic forms of the same QR200 code."""
from bench import *
from learning import *
from experiment import load_model
from prepare import rref
def form(seed):
    h,_,_=matrix();order=list(range(200));random.Random(seed).shuffle(order)
    hr=[sum(((row>>j)&1)<<i for i,j in enumerate(order)) for row in h]
    rr,piv=rref(hr,200);free=[j for j in range(200) if j not in piv]
    perm=[order[j] for j in piv+free]
    cols=[sum(((row>>j)&1)<<i for i,row in enumerate(rr)) for j in piv+free]
    assert cols[:100]==[1<<i for i in range(100)]
    return h,cols,perm
@torch.inference_mode()
def run(control=False):
    model=load_model('numeric',int(json.loads((ROOT/'chosen.json').read_text())['numeric'][7:]))
    tr={q['w'] for q in json.loads((ROOT/'split.json').read_text())['train']['samples']}
    rng=random.Random(246803)
    with (ROOT/('results/guard_controls.jsonl' if control else 'results/confirmation.jsonl')).open('w',buffering=1) as log:
        for seed in [73141,98761,118807,791951]:
            h,cols,perm=form(seed);feat=Completion(cols)
            for a in random.Random(seed+1).sample(range(100,200),16):
                graph,moves=graph_for(cols,a);alg=BeamSearchAlgorithm(graph)
                jobs=(['hamming_guard','random_guard','numeric_guard'] if control else ['hamming','completion','learned_tie','random_tie','numeric','numeric_guard']);rng.shuffle(jobs)
                for name in jobs:
                    step=0;earliest=None
                    def score(x):
                        nonlocal step,earliest
                        step+=1
                        if name=='hamming':return x[:,::2].sum(1)
                        p=pack_tensor(x);f=torch.from_numpy(feat(p,a));basis=f[:,-1]
                        if earliest is None and int(basis.min())+step<=31:earliest=step
                        if name=='completion':return basis
                        if name.endswith('_guard') and earliest is not None:return basis
                        if name=='hamming_guard':return x[:,::2].sum(1)
                        if name in ('numeric','numeric_guard'):return model(f)
                        if name=='learned_tie':return basis.double()+torch.atan((model(f)-basis).double())/4
                        z=p[:,0]^(p[:,1]*np.uint64(0x9E3779B97F4A7C15))^np.uint64(seed*200+a)
                        z=(z^(z>>30))*np.uint64(0xBF58476D1CE4E5B9)
                        z=(z^(z>>27))*np.uint64(0x94D049BB133111EB);z=z^(z>>31)
                        noise=torch.from_numpy((z>>12).astype(float))*2**-54
                        return noise if name=='random_guard' else basis.double()+noise
                    x=encode(cols[a]);pred=Predictor(graph,score);tic=time.perf_counter_ns()
                    r=alg.search(start_state=x,predictor=pred,beam_width=32,max_steps=31,return_path=True)
                    ns=time.perf_counter_ns()-tic
                    word=check(r.path,cols[a],moves,h,cols,perm,a,1<<perm[a])
                    if word:assert int(word,16).bit_count()==32
                    if earliest is not None and name!='numeric':assert word
                    print(json.dumps(dict(seed=seed,a=a,method=name,ns=ns,word=word,seen_training=word in tr,path=r.path,earliest=earliest)),file=log)
            print('completed form',seed,flush=True)
if __name__=='__main__':run('--controls' in sys.argv)
