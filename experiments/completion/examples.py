from learning import *
def shortest_subsets(cols,route):
    d={0:0}
    for i in route:d.update({s^cols[i]:n+1 for s,n in list(d.items())})
    assert len(d)==1<<len(route)
    return d
def make():
    _,cols,_=matrix();features=Completion(cols);rng=np.random.default_rng(7633)
    split=json.loads((ROOT/'split.json').read_text());raw=[];numeric=[]
    for idx,q in enumerate(split['train']['samples']):
        a=q['a'];legal=[c for i,c in enumerate(cols) if i!=a]
        d=[4,8,12][idx%3];route=q['route'][-d:]
        exact=shortest_subsets(cols,route);front=[xor_indices(cols,route)]
        for t in range(1,d):
            states=list(dict.fromkeys(s^c for s in front for c in legal))
            packed=pack(states);fs=features(packed,a)
            pos=np.array([i for i,s in enumerate(states) if exact.get(s,-1)==d-t],dtype=int)
            assert len(pos)
            # Alternate the reference policy; use independent tie permutations.
            heuristic=fs[:,0 if idx%2 else 6]
            perm=rng.permutation(len(states))
            order=perm[np.argsort(heuristic[perm],kind='stable')]
            is_pos=np.zeros(len(states),dtype=bool);is_pos[pos]=True
            neg=order[~is_pos[order]]
            for p in rng.choice(pos,min(4,len(pos)),replace=False):
                selected=[p,*rng.choice(neg[:64],10,replace=False),*rng.choice(neg,5,replace=False)]
                numeric.append(fs[selected]);raw.append(raw_features(packed[selected],a))
            retained=order[:32].copy()
            if not np.any(is_pos[retained]):retained[-1]=rng.choice(pos)
            front=[states[i] for i in retained]
    np.savez_compressed(ROOT/'examples.npz',numeric=np.asarray(numeric),raw=np.asarray(raw))
    print(len(raw),'rank lists of 16',flush=True)
if __name__=='__main__':make()
