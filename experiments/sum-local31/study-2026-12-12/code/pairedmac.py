"""Repeat Gurobi formulation in distance-week/exact.py on common48; one CPU per method."""
import os,sys,platform,random,json,time,subprocess
from pathlib import Path
import numpy as np
from compareall import qp,now
from web171plan import freeze
from commonspec import inputs
import qecmethods as qm
P=Path
SEED=81000187
def getg():
    import gurobipy as gp
    assert gp.gurobi.version()==(14,0,0)
    env=gp.Env(empty=True);env.setParam("OutputFlag",0);env.start()
    return gp,env
def grb(gp,env,raw,h,sec):
    start=now();a=qm.matrix(raw)
    ev=[];term='limit';cert=None
    with gp.Model(env=env)as model:
        model.Params.Threads=1
        x=model.addVars(a.shape[1],vtype=gp.GRB.BINARY)
        model.setObjective(x.sum())
        model.addConstr(x.sum()>=1)
        for row in a:
            model.addConstr(gp.quicksum(x[i]for i in np.flatnonzero(row))==2*model.addVar(vtype=gp.GRB.INTEGER))
        parity=[]
        for row in qm.loadq().defaultLogicals(a,1):
            bit=model.addVar(vtype=gp.GRB.BINARY)
            parity.append(bit)
            model.addConstr(gp.quicksum(x[i]for i in np.flatnonzero(row))==bit+2*model.addVar(vtype=gp.GRB.INTEGER))
        model.addConstr(gp.quicksum(parity)>=1)
        def emit(s):
            t=now()-start
            if len(s)>0 and (not ev or len(s)<ev[-1][1]):ev.append([t,len(s),s])
        def cb(m,where):
            if where==gp.GRB.Callback.MIPSOL:
                v=m.cbGetSolution(x)
                s=[i+1 for i in x if v[i]>.5]
                if not ev or len(s)<ev[-1][1]:
                    # Do not accept heuristic proposals that have not passed the H check.
                    if s and not np.any(a[:,np.array(s)-1].sum(axis=1)%2):emit(s)
        prep=now()-start
        model.Params.TimeLimit=max(.00001,sec-prep-.02)
        try:
            model.optimize(cb)
            if model.Status==gp.GRB.OPTIMAL:
                term='proved';cert=now()-start
            if model.SolCount:emit([i+1 for i in x if x[i].X>.5])
            details=dict(status=model.Status,solutions=model.SolCount,nodes=int(model.NodeCount),bound=model.ObjBound if np.isfinite(model.ObjBound) else None)
        except gp.GurobiError as e:
            if e.errno!=10010:raise
            assert not ev
            term='size_limit';details=dict(status=10010)
        details.update(nvars=model.NumVars,ncons=model.NumConstrs,prep=prep)
    wall=now()-start
    qp.verify(h,raw.read_bytes(),ev,wall)
    return dict(method='Gurobi',wall=wall,events=ev,counts=details,term=term,proof_time=cert)
def pair(h,name,sec,gp,env):
    p=P('inputs',h['id']+'.txt')
    if name=='Gurobi':return grb(gp,env,p,h,sec)
    assert name=='local'
    spec=json.load(open('results/common48/plan.json'))['methods']['local']
    e,c,t=qp.native(P("build"),p,spec,name,SEED,sec);qp.verify(h,p.read_bytes(),e,t)
    assert e
    return dict(method=name,wall=t,events=e,counts=c,term='search',proof_time=None)
def warm(gp,env):
    p=P('ghcheck/H/CT_5.txt');b=p.read_bytes()
    h=dict(n=5,sha256=qp.digest(b))
    m=grb(gp,env,p,h,90.)
    assert m['term']=='proved' and m['events'][-1][1]==2,m
    print('Gurobi warmup valid')
def main(mode):
    H=inputs("common48");gp,env=getg();warm(gp,env)
    if mode=='qa':
        for v in ['common480000','common481602','common483101','common484601']:
            h=next(h for h in H if h['id']==v)
            for name in ['Gurobi','local']:
                r=pair(h,name,1.3,gp,env)
                print(v,name,r['term'],r['counts'].get('nvars'),len(r['events']),round(r['wall'],2))
        return
    dest=P("results/macpair");g=random.Random(1972745);names=[]
    for f in sorted(set(h['family']for h in H)):
        q=[h for h in H if h['family']==f];g.shuffle(q);names.append(q)
    groups=[]
    for wave in zip(*names):
        for v in g.sample(wave,len(wave)):groups.append([v['id'],g.sample(['Gurobi','local'],2)])
    sha=freeze(dest/'plan.json',dict(groups=groups,seed=SEED,sec=120,methods=['Gurobi','local'],code=qp.digest(P(__file__).read_bytes()),binary=qp.digest(P("build/geosearch").read_bytes())))
    ref={h['id']:h for h in H};print(sha,len(ref),sys.version.split()[0],platform.machine(),flush=True)
    for i,(ident,order) in enumerate(groups):
        q=dest/(ident+'.json')
        if q.exists():
            o=json.load(open(q));assert o['plan']==sha and [r['method']for r in o['rows']]==order;continue
        h=ref[ident];p=P('inputs',ident+'.txt')
        assert qp.digest(p.read_bytes())==h['sha256']
        rows=[]
        for m in order:
            p.read_bytes()
            r=pair(h,m,120.,gp,env);rows.append(r)
            print(i,ident,m,r['term'],len(r['events']),round(r['wall'],3),flush=True)
        freeze(q,dict(id=ident,plan=sha,rows=rows))
    env.dispose()
if __name__=="__main__":main(sys.argv[1])
