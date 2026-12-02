"""Summarize measured trials, certify reported paths, diagnose first-step pruning."""
import statistics,csv
from bench import *
@torch.inference_mode()
def analyze():
    h,cols,perm=matrix();qs=read_queries()
    net=model();net.load_state_dict(torch.load(ROOT/'pilgrim.pt',weights_only=True));net.eval()
    logs=[json.loads(l) for l in (ROOT/'results/search.jsonl').read_text().splitlines()]
    assert len({(r['anchor'],r['method'],r['remaining']) for r in logs})==len(logs)==32*2*4
    first={}
    for q in qs:
        a=q['anchor'];g,moves=graph_for(cols,a)
        context=torch.tensor([((a-100)>>j)&1 for j in range(7)])
        for d in (4,8):
            useful=q['route'][-d:]
            start=xor_indices(cols,useful)
            layer=g.get_neighbors(g.encode_states(encode(start)))
            layer,hashes=g.get_unique_states(layer);states=g.decode_states(layer)
            good={tuple(encode(start^cols[i])) for i in useful}
            good_ids={i for i,row in enumerate(states.tolist()) if tuple(row) in good}
            assert len(good_ids)==d
            scores={'hamming':(states!=g.central_state).sum(dim=1),'pilgrim':net(torch.cat([states[:,::2],context.expand(len(states),-1)],dim=1))}
            for m,vec in scores.items():
                top=torch.argsort(vec).tolist()[:32]
                first[a,m,d]=len(good_ids.intersection(top))
        for r in [r for r in logs if r['anchor']==a]:
            d=r['remaining'];start=cols[a] if d==31 else xor_indices(cols,q['route'][-d:])
            mask=(1<<perm[a])^sum(1<<perm[i] for i in ([] if d==31 else q['route'][:-d]))
            assert check(r['path'],start,moves,h,cols,perm,a,mask)==r['word']
            if r['word']:
                assert len(r['path'])==d and int(r['word'],16).bit_count()==32
                if d in (4,8):assert first[a,r['method'],d]
    rows=[]
    for d in (31,8,4,1):
        for m in ['pilgrim','hamming']:
            grp=[r for r in logs if r['remaining']==d and r['method']==m]
            ts=[r['ns']/1e6 for r in grp]
            rows.append(dict(steps=d,method=m,queries=len(grp),solved=sum(bool(r['word']) for r in grp),
                             hits_30us=sum(bool(r['word']) and r['ns']<=30000 for r in grp),median_ms=round(statistics.median(ts),3),
                             first_step_survived=sum(first[r['anchor'],m,d]>0 for r in grp) if d in (4,8) else ''))
    with (ROOT/'results/summary.csv').open('w',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=rows[0],lineterminator='\n');writer.writeheader();writer.writerows(rows)
    print(rows)
if __name__=='__main__':analyze()
