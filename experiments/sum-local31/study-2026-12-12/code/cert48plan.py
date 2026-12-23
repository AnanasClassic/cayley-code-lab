"""Prespecified encounter on the open 48-family sample."""
from commonspec import *
def panel(H,arms,sec,seed,key,title,src):
    r=random.Random(key)
    fs=defaultdict(list)
    for h in H:fs[h['family']].append(h['id'])
    assert len(set(map(len,fs.values())))==1
    for v in fs.values():r.shuffle(v)
    G=[]
    for wave in zip(*fs.values()):
        G.extend([v,seed,r.sample(list(arms),len(arms))]for v in r.sample(wave,len(wave)))
    pl=dict(groups=G,methods=arms,seconds=float(sec),input='inputs',source=src,seeds=[seed],shuffle=key,families=len(fs))
    print(title,len(G),len(arms),len(G)*len(arms),'trials',len(G)*len(arms)*sec/3600,'CPU h')
    print(freeze(P('results',title,'plan.json'),pl))
def arms():
    d={'local':json.load(open('results/common48/plan.json'))['methods']['local']}
    d.update({m:m for m in ['GUAVA-MW','BZ5','BZ-vector','m4riCC','MIP-SCIP','CLISAT','peel']+STIM})
    return d
if __name__=="__main__":
    panel(inputs('common48'),arms(),120.,81000187,483935732,'cert48','common48')
