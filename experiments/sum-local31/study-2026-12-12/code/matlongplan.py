"""Independent ten-minute generalization panel in balanced 144-pair waves."""
import collections,hashlib,json,random
from pathlib import Path
import matfitplan as mp
SEEDS=(69241181,69241182,69241183)
SECONDS=600.
SHUFFLE=15602655
def arms():
    fit=mp.arms();rank=json.load(open('tables/matfit-winners.json'))
    assert list(rank)==mp.C and sorted(sum(rank.values(),[]))==sorted(fit)
    A={name:fit[rank[name][0]]for name in mp.C}
    assert all(rank[k][0].startswith(k) for k in mp.C)
    A['part']=fit['prior22']
    assert all(a.split('|')[0]==A['part']for k,a in A.items()if k not in('prior','part'))
    return A
def schedule(A):
    G=collections.defaultdict(list)
    H=json.load(open('matlong.json'));train=set()
    for label in ('matdev','matfit','divfit','diverse'):
        train.update(x['rref_sha256']for x in json.load(open(label+'.json')))
    hh={x['rref_sha256']for x in H}
    assert len(hh)==len(H)==288 and not hh&train
    for v in H:G[v['family']].append(v['id'])
    assert len(G)==48 and set(map(len,G.values()))=={6}
    M=list(dict.fromkeys(A.values()))
    assert 5<=len(M)<=6
    rng=random.Random(SHUFFLE)
    for x in G.values():rng.shuffle(x)
    groups=[]
    for j in range(6):
        w=[[x[j],s,rng.sample(M,len(M))]for x in G.values() for s in SEEDS]
        rng.shuffle(w);groups.extend(w)
    return dict(groups=groups,seconds=SECONDS,rounds=0,shuffle_seed=SHUFFLE,methods=A)
def save():
    P=schedule(arms())
    dest=Path('results/matlong/plan.json')
    dest.parent.mkdir(parents=True,exist_ok=True)
    b=json.dumps(P,separators=(',',':'))+'\n'
    if dest.exists():assert b==dest.read_text()
    else:dest.write_text(b)
    runs=len(P['groups'])*len(P['groups'][0][2])
    print('matlong',runs,'runs',round(runs*SECONDS/3600),'CPU h',hashlib.sha256(b.encode()).hexdigest())
if __name__=='__main__':save()
