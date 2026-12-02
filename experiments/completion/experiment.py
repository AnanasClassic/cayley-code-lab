import argparse
from bench import *
from learning import *
from itertools import combinations
def load_model(family,epoch):
    m=(Ranker if family=='numeric' else raw_model)()
    m.load_state_dict(torch.load(ROOT/f'{family}{epoch}.pt',weights_only=True));return m.eval()

@torch.inference_mode()
def run(phase):
    h,cols,perm=matrix();split=json.loads((ROOT/'split.json').read_text());quality=phase=='validation'
    anchors=split[phase]['anchors'];samples=split[phase]['samples'];feat=Completion(cols)
    if quality:
        names=[f'{f}{e}' for f in ('raw','numeric') for e in (2,6,12)]
    else:
        cfg=json.loads((ROOT/'chosen.json').read_text())
        names=['hamming','completion',cfg['raw'],cfg['numeric']]
    models={n:load_model('numeric' if n.startswith('numeric') else 'raw',int(n.removeprefix('numeric').removeprefix('raw'))) for n in names if n not in ('hamming','completion')}
    rng=random.Random(28614);witnesses={q['w'] for q in split['train']['samples']}
    archives=[]
    with (ROOT/f'results/{phase}.jsonl').open('w',buffering=1) as log:
        for idx,a in enumerate(anchors):
            graph,moves=graph_for(cols,a);alg=BeamSearchAlgorithm(graph)
            context=torch.tensor([((a-100)>>j)&1 for j in range(7)])
            def scorer(name,x):
                if name=='hamming':return x[:,::2].sum(1)
                if name.startswith('raw'):return models[name](torch.cat([x[:,::2],context.expand(len(x),-1)],dim=1))
                fs=torch.from_numpy(feat(pack_tensor(x),a))
                if name=='completion':return fs[:,-1]
                return models[name](fs)
            jobs=[(n,q,8) for n in names for q in samples if q['a']==a]
            if not quality:jobs.extend((n,None,31) for n in names)
            rng.shuffle(jobs)
            for n,q,d in jobs:
                route=[] if q is None else q['route']
                start=cols[a] if q is None else xor_indices(cols,route[-8:])
                mask=(1<<perm[a])^sum(1<<perm[i] for i in (route[:-8] if q else []))
                retained=[]
                targets=[{tuple(bits(xor_indices(cols,c))) for c in combinations(route[-8:],8-t)} for t in range(1,5)] if d==8 else []
                def policy(states):
                    v=scorer(n,states)
                    if len(retained)<len(targets):
                        top=states[torch.argsort(v)[:32],::2].tolist()
                        retained.append(sum(tuple(s) in targets[len(retained)] for s in top))
                    return v
                pred=Predictor(graph,policy);x=encode(start)
                tic=time.perf_counter_ns()
                res=alg.search(start_state=x,predictor=pred,beam_width=32,max_steps=d,return_path=True)
                ns=time.perf_counter_ns()-tic
                word=check(res.path,start,moves,h,cols,perm,a,mask)
                if word:assert int(word,16).bit_count()==32
                item=dict(a=a,method=n,d=d,control=q['w'] if q else None,word=word,seen_training=word in witnesses,
                          ns=ns,retained=retained,path=res.path)
                print(json.dumps(item,separators=(',',':')),file=log);archives.append(item)
            if (idx+1)%12==0:print(phase,idx+1,flush=True)
    if quality:
        def score(n):
            rs=[r for r in archives if r['method']==n]
            return sum(r['word'] is not None for r in rs),sum(r['retained'][-1]>0 for r in rs),-int(n.removeprefix('raw').removeprefix('numeric'))
        choice={f:max([n for n in names if n.startswith(f)],key=score) for f in ('numeric','raw')}
        (ROOT/'chosen.json').write_text(json.dumps(choice)+'\n');print(choice,flush=True)
if __name__=='__main__':run(sys.argv[1])
