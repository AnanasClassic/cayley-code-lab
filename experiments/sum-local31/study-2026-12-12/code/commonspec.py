from qpanel import *
from web171plan import freeze
from collections import defaultdict,Counter
def inputs(label):
    H=json.load(open(label+'.json'))
    u=json.load(open("docs/"+label.upper()+"-bank.json"))
    a=set(map(tuple,u['shapes']))
    pairs={(x['n'],x['k'])for x in H}
    assert len(pairs)==len({x['rref_sha256']for x in H})==len(H) and not a & pairs
    assert len({x['sha256']for x in H})==len(H)
    for h in H:assert digest(Path("inputs",h['id']+'.txt').read_bytes())==h['sha256']
    print(label,len(H),len(a),len(u['manifests']),len({h['family'] for h in H}),'disjoint',[(a,min(h[a]for h in H),max(h[a]for h in H))for a in ['n','k','r']])
    return H
def schedule(label,H,arms,t,seeds,num,order):
    fs=defaultdict(list);r=random.Random(order)
    for h in H:fs[h['family']].append(h['id'])
    assert len(set(map(len,fs.values())))==1
    for v in fs.values():r.shuffle(v)
    n=len(next(iter(fs.values())))
    G=[]
    for i in range(n):
        for s in seeds:
            current=[[v[i],s,r.sample(list(arms),len(arms))]for v in fs.values()]
            r.shuffle(current);G.extend(current)
    pl=dict(groups=G,methods=arms,seconds=float(t),input='inputs',seeds=seeds,shuffle=order,families=len(fs))
    assert len(seeds)==num
    print(label,len(G),len(arms),len(G)*len(arms),'trials',len(G)*len(arms)*t/3600,'CPU h')
    print(freeze(Path(label+'.json'),H),freeze(P('results',label,'plan.json'),pl))

