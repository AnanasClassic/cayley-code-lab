from divfitplan import *
from random import Random
from collections import Counter
import hashlib
def winners():
    return json.load(open("tables/divfit-winners.json"))
def arms(W=None):
    if W is None:W=winners()
    M=design()
    win={k:M[W[k][0]]for k in ('part','whole','regular')}
    a=win['part'];base=a.split('/');fl=int(base[1]);assert fl&255==61
    def adj(flags=None,den=None,walk=None,local=None):
        d=base.copy()
        if flags is not None:d[1]=str(flags)
        if den is not None:d[5]=den
        if walk is not None:d[6]=walk
        if local is not None:d[7]=local
        return '/'.join(d)
    top=W["part"][0]
    assert adj(fl-16)==M[top.replace("part","whole")]
    neutral="hit-zero-8-2-3-18-100-64-256-2048-135"
    win.update(dict(samewhole=adj(fl-16),direct=adj(1),neutral=adj(walk=neutral),leaf=adj(local='none'),
             nosplit=adj(fl-1),basic=adj(128,den=D),full=D,translate=Y,tiles=J,
             prior=U,degree='degree',SD='sd-0-14-4-50-0',SUM='sum-0-15-4',MLP='mlp-0-15-4',
             RL='rl',branch='branch',lookahead='joint',tail='tail',rwAuto='rwAuto',
             QDistEvol='QDistEvol',QDistRndMW='QDistRndMW'))
    # The next three are full policies with the dense branch alone changed.
    for k in ('full','translate','tiles'):win[k]=adj(den=win[k])
    return win
def short():
    H=json.load(open("diverse.json"))
    assert len({v['rref_sha256']for v in H})==len(H)==576
    assert not {x['rref_sha256']for x in json.load(open('divfit.json'))}&{x['rref_sha256']for x in H}
    assert sorted(Counter(v['family']for v in H).values())==[18]*32
    A=arms();M=list(dict.fromkeys(A.values()))
    print("short",len(M),"unique policies",winners())
    print([(a,k)for j,(a,x)in enumerate(A.items())for k in list(A)[:j]if x==A[k]])
    make("diverse",[v['id']for v in H],[649015334,649015335,649015336],M,4.,707014109)
def subset():
    H=json.load(open("diverse.json"));rng=Random(4719375)
    F=sorted({v['family']for v in H})
    selected=[h for g in F for h in rng.sample([v['id']for v in H if v['family']==g],6)]
    assert len(set(selected))==192
    return selected
if __name__=="__main__":short()
