"""Shared isolated driver for old and common search kernels."""
import panorun as pa
from matchplan import S0,SP,SF,L0,LF,mat,SD,L
from pathlib import Path
import json,os,sys,subprocess,gzip
from launch import clock as monotonic
select0=pa.select
def select(m):
    if m.startswith('m-'):return'matched'
    if m.startswith('z-'):return'm_scalar'
    return select0(m)
def replay(names,rounds=103):
    # Test all distinct storage layouts, scalar/vector code, exact operation traces.
    import check
    total=0;events=0
    for name in names:
        prog=Path(os.environ.get('BINDIR','build'))
        def go(method,file=None):
            nonlocal total,events
            app=prog/(file or select(method));param='m-'+method[2:]if method.startswith('z-')else method
            cmd=[str(app),'inputs/'+name+'.txt',param,'7883104','120',str(monotonic()),str(rounds)]
            p=subprocess.run(cmd,capture_output=True,text=True,env={**os.environ,'VALIDATE':'1'},check=True)
            ev=check.parse(p.stdout);check.verify(name,ev)
            rows=[s.split()for s in p.stdout.splitlines()]
            v=next(a[1:-1]for a in rows if a[0]=='S')
            traj=[a[2:]for a in rows if a[0]in ('W','U')]
            z=next((a[2:]for a in rows if a[:2]==['F','m']),None)
            total+=1;events+=len(ev)
            assert int(v[0])==rounds
            return v,traj,z
        a,b,c,d,e,f,g=[go(x)for x in [S0,SP,SF,L0,LF,L,SD]]
        assert a==b==c and d==e and a[:2]==g[:2] and d[:2]==f[:2],(name,a[0],g[0],d[0],f[0])
        assert a[2][0]==d[2][0]
        multi=[mat(3,48,14,0,1,2),mat(4,48,14,1,0,2),mat(5,64,20,0,0,1),mat(6,48,15,1,1,1,1),mat(6,64,19,1,0,3),mat(4,48,13,1,1,1,0)]
        for x in [S0,SP,SF,L0,LF]+multi:
            t=go(x)
            assert t[2][0]==a[2][0]
            if (prog/'m_scalar').exists():assert t==go(x,'m_scalar'),(name,x)
            if x.split('-')[2]=='48':
                w=x.split('-');w[7]=str(1-int(w[7]))
                assert go('-'.join(w))==t
    print('fixed basis checks',len(names),'matrices',total,'trajectories',events,'witnesses',rounds,'rounds, all historical S and L records equal, paths equal')
def run(name,m,seed,sec):
    if not m.startswith('z-'):return oldrun(name,m,seed,sec)
    old=pa.select
    assert m[2:].split('-')[0].isdigit()
    try:
        pa.select=lambda x:'m_scalar'
        return oldrun(name,'m-'+m[2:],seed,sec)
    finally:pa.select=old
oldrun=pa.run
if __name__=='__main__':
    label=sys.argv[1];pa.select=select;pa.run=run
    if len(sys.argv)>2 and sys.argv[2]=='replay':
        cases={d['family']:d['id']for d in pa.inputs(label)}
        x=list(cases.values())[int(os.getenv('SLURM_PROCID',0))::int(os.getenv('SLURM_NTASKS',1))]
        replay(x,min(512,int(os.getenv('REPLAY_ROUNDS','103'))))
    else:pa.runall(label)
