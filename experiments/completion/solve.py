"""Use unmodified CayleyPy for the learned prefix, then return an explicit verified completion."""
import argparse
from confirmation import form
from bench import *
from learning import *
from experiment import load_model

class AvailableCompletion(Exception):
    def __init__(self,path,step):
        self.path=path
        self.step=step

@torch.inference_mode()
def solve(seed,a,net):
    h,cols,perm=form(seed)
    graph,moves=graph_for(cols,a)
    move_id={i:j for j,i in enumerate(moves)}
    features=Completion(cols)
    start=encode(cols[a])
    alg=BeamSearchAlgorithm(graph)
    begin=time.perf_counter_ns()
    hashes=[graph.hasher.make_hashes(graph.encode_states(start))]
    def score(states):
        p=pack_tensor(states)
        f=torch.from_numpy(features(p,a))
        step=len(hashes);index=int(torch.argmin(f[:,-1]))
        if step+int(f[index,-1])<=31:
            s=int(p[index,0])|(int(p[index,1])<<64)
            # Reconstruct the winning prefix from exactly the layers retained by CayleyPy.
            prefix=graph.restore_path(hashes,states[index])
            cost=s.bit_count();free=None;residual=s
            for j in range(100,200):
                if j==a:continue
                t=s^cols[j];v=1+t.bit_count()
                if v<cost:cost,free,residual=v,j,t
            suffix=([free] if free is not None else [])+[i for i in range(100) if residual>>i&1]
            assert cost==int(f[index,-1]) and len(prefix)+len(suffix)<=31
            raise AvailableCompletion(prefix+[move_id[j] for j in suffix],step)
        scores=net(f)
        keep=torch.argsort(scores)[:32]
        hashes.append(graph.hasher.make_hashes(graph.encode_states(states[keep])))
        return scores
    try:
        result=alg.search(start_state=start,predictor=Predictor(graph,score),beam_width=32,max_steps=31,return_path=True)
        path=result.path;step=result.path_length if result.path_found else None
    except AvailableCompletion as finish:
        path=finish.path;step=finish.step
    word=check(path,cols[a],moves,h,cols,perm,a,1<<perm[a])
    if word:assert int(word,16).bit_count()==32
    return dict(seed=seed,a=a,path=path,word=word,step=step,ns=time.perf_counter_ns()-begin)

def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--seed',type=int,default=73141);parser.add_argument('--anchor',type=int,default=100,choices=range(100,200),metavar='100..199')
    parser.add_argument('--confirm',action='store_true');args=parser.parse_args()
    net=load_model('numeric',int(json.loads((ROOT/'chosen.json').read_text())['numeric'][7:]))
    if not args.confirm:
        print(json.dumps(solve(args.seed,args.anchor,net)));return
    rows=[json.loads(l) for l in (ROOT/'results/confirmation.jsonl').read_text().splitlines()]
    with (ROOT/'results/direct_finish.jsonl').open('w',buffering=1) as out:
        for ref in rows:
            if ref['method']!='numeric_guard':continue
            r=solve(ref['seed'],ref['a'],net)
            assert bool(r['word'])==bool(ref['word']) and r['step']==ref['earliest']
            print(json.dumps(r,separators=(',',':')),file=out)
if __name__=='__main__':main()
