from qpanel import *
SEEDS=[2081024,2081025,2081026]
ORDER=19326841
METHODS=['part','local','SD','SUM','MLP','rw0','rw5','rwA0','rwAuto']+CLASSIC
def freeze(p,doc):
    s=json.dumps(doc,separators=(',',':'))+'\n'
    p.parent.mkdir(exist_ok=True,parents=True)
    if p.exists():assert p.read_text()==s,p
    else:p.write_text(s)
    return digest(s.encode())
def specification():
    book=json.loads(P('ghcheck/benchmarks.json').read_bytes());H=[]
    for r in book:
        i=r['id'];p=P('ghcheck/H',i+'.txt');b=p.read_bytes()
        n,rank,z=canonical(b)
        assert n==r['n'] and n-rank==r['k'] and digest(b)==r['H_sha256']
        H.append(dict(id=i,n=n,k=n-rank,family=r['group'],sha256=digest(b),rref_sha256=z))
    assert len({h['rref_sha256']for h in H})==len(H)==171
    table=algorithms();methods={k:table[k]for k in METHODS+STIM}
    g=random.Random(ORDER);tasks=[]
    for s in SEEDS:
        ms=METHODS+STIM if s==SEEDS[0]else METHODS
        items=[(h['id'],s,g.sample(ms,len(ms)))for h in H]
        g.shuffle(items);tasks.extend(items)
    obj=dict(groups=tasks,methods=methods,seconds=120.,shuffle=ORDER,input='ghcheck/H',seeds=SEEDS)
    return H,obj
if __name__=="__main__":
    h,p=specification()
    print("web171",len(p["groups"]),len(METHODS),sum(len(g[2])for g in p["groups"]))
    print(freeze(Path('web171.json'),h),freeze(Path('results/web171/plan.json'),p))
