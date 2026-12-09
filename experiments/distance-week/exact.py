from run import cases,matrix,save,verified
from codedistance.distance import defaultLogicals,HL2DEM,DEM2WCNF,DEM2L,MIPDist
import gurobipy as gp
from ortools.linear_solver import pywraplp
import subprocess,signal,re,time,os,sys,traceback
import numpy as np
from pathlib import Path
limit=5
def gurobi(h):
    # Webster's binary model with the local Gurobi environment.
    model=gp.Model()
    model.Params.OutputFlag=0
    model.Params.Threads=1
    model.Params.TimeLimit=limit
    x=model.addVars(h.shape[1],vtype=gp.GRB.BINARY)
    model.setObjective(x.sum())
    model.addConstr(x.sum()>=1)
    for row in h:
        model.addConstr(gp.quicksum(x[i] for i in np.flatnonzero(row))==2*model.addVar(vtype=gp.GRB.INTEGER))
    parity=[]
    for row in defaultLogicals(h,1):
        bit=model.addVar(vtype=gp.GRB.BINARY)
        parity.append(bit)
        model.addConstr(gp.quicksum(x[i] for i in np.flatnonzero(row))==bit+2*model.addVar(vtype=gp.GRB.INTEGER))
    model.addConstr(gp.quicksum(parity)>=1)
    model.optimize()
    status='completed' if model.Status==gp.GRB.OPTIMAL else 'timeout'
    if not model.SolCount:return status,None
    return status,[round(x[i].X) for i in range(len(x))]
def scip(h,l):
    # Record the solver return code discarded by codeDistance 0.0.6.
    original=pywraplp.Solver.Solve
    status=[]
    def solve(solver,*args):
        value=original(solver,*args)
        status.append(value)
        return value
    pywraplp.Solver.Solve=solve
    try:
        w,x,_=MIPDist(h,l,params={'maxTime':limit,'nThreads':1})
    finally:pywraplp.Solver.Solve=original
    return ('completed' if status==[0] else 'timeout'),x if w else None
def sat(h,l):
    path=Path('tmp')/'case.wcnf'
    path.write_text(DEM2WCNF(h,l))
    proc=subprocess.Popen([os.environ['SAT'],'-bm','-m',str(path)],stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True)
    try:out=proc.communicate(timeout=limit)[0]
    except subprocess.TimeoutExpired:
        proc.send_signal(signal.SIGINT)
        try:out=proc.communicate(timeout=1)[0]
        except subprocess.TimeoutExpired:
            proc.kill()
            out=proc.communicate()[0]
    status='completed' if 's OPTIMUM FOUND' in out else 'timeout'
    if proc.returncode not in (0,10,20,30,-2,-9) and status!='completed':raise ValueError(out[-300:])
    words=re.findall(r'^v ([01]+)\s*$',out,re.M)
    if not words and status=='completed':raise ValueError(out[-500:])
    return status, np.array(list(words[-1][:h.shape[1]]),dtype=int) if words else None
for method in sys.argv[1:]:
    for c in cases:
        if (Path('rows')/method/(c['id']+'.json')).exists():continue
        try:
            h=matrix(c)
            start=time.monotonic()
            if method=='Gurobi':
                status,x=gurobi(h)
            else:
                dem,ix,_,n=HL2DEM(h,defaultLogicals(h,1),1,True)
                status,x=(scip if method=='MIP-SCIP' else sat)(dem[:len(h)],dem[len(h):])
                if x is not None:x=DEM2L(x,ix,n,1)
            rec=dict(seconds=time.monotonic()-start,status=status,limit=limit)
            if x is not None:
                w=int(np.asarray(x,dtype=np.int64).sum())
                rec.update(weight=w,support=verified(h,w,x))
            save(method,c,rec)
        except Exception:
            print(c['id'],flush=True)
            traceback.print_exc()
            if c==cases[0]:raise
