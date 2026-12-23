from splitmap import *
def split():
    p=json.load(open("results/poltrain/plan.json"))
    a=[x for s in ('energetic','levelwork')for x in read(s)];by={x['id']:x for x in a}
    t=set(p['train']);v=set(j for j,_ in p['valid'])
    used=C(j for b in p['batches']for j,s in b)
    assert len(t)==260 and len(v)==130 and not(t&v) and set(used)<=t and len(by)==len(a)==390
    print('elig',len(t),'sampled',len(used),'draws',sum(used.values()),'validation',len(v))
    for k,g in [('poltrain-set',t),('polvalid-set',v)]:
        s=json.dumps([dict(by[i],draws=used[i] if k=='poltrain-set' else None)for i in sorted(g)],separators=(',',':'))+'\n'
        path=Path(k+'.json')
        if path.exists():assert path.read_text()==s
        else:path.write_text(s)
    phases=['poltrain-set','polvalid-set','polhold']
    return analyze(phases,list(itertools.combinations(phases,2)),suffix='policy-split',extra=False)
if __name__=='__main__':split()
