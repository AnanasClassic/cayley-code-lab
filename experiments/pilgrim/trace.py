"""Trace exactly when all shortest completions disappear on eight-move queries."""
from itertools import combinations
from bench import *
@torch.inference_mode()
def run():
    _,cols,_=matrix();qs=read_queries()
    net=model();net.load_state_dict(torch.load(ROOT/'pilgrim.pt',weights_only=True));net.eval()
    expected={(r['anchor'],r['method']):bool(r['word']) for l in (ROOT/'results/search.jsonl').read_text().splitlines() if (r:=json.loads(l))['remaining']==8}
    rows=[]
    for q in qs:
        a=q['anchor'];g,moves=graph_for(cols,a);alg=BeamSearchAlgorithm(g)
        context=torch.tensor([((a-100)>>j)&1 for j in range(7)])
        suffix=q['route'][-8:];start=xor_indices(cols,suffix)
        targets=[{tuple(bits(xor_indices(cols,subset))) for subset in combinations(suffix,8-step)} for step in range(1,9)]
        for name in ('hamming','pilgrim'):
            retained=[]
            def score(states):
                vals=(states!=g.central_state).sum(1) if name=='hamming' else net(torch.cat([states[:,::2],context.expand(len(states),-1)],dim=1))
                if len(retained)<7:
                    top=states[torch.argsort(vals)[:32],::2].tolist()
                    retained.append(sum(tuple(s) in targets[len(retained)] for s in top))
                return vals
            r=alg.search(start_state=encode(start),predictor=Predictor(g,score),beam_width=32,max_steps=8)
            assert r.path_found==expected[a,name] and len(retained)==7
            survive=[x>0 for x in retained]+[r.path_found]
            assert survive==sorted(survive,reverse=True)
            rows.append(dict(anchor=a,method=name,counts=retained,found=r.path_found))
    (ROOT/'results/trace8.json').write_text(json.dumps(rows,indent=2)+'\n')
    for m in ['pilgrim','hamming']:
        series=[r for r in rows if r['method']==m]
        print(m,[sum(r['counts'][i]>0 for r in series) for i in range(7)],sum(r['found'] for r in series))
if __name__=='__main__':run()
