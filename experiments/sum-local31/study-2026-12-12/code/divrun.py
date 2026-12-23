from pathlib import Path
import divpanel as p
import sys,os,json
BASE=p.select;start=p.run
TAGS=['mlp-0-15-4','sum-0-15-4','branch','rl','joint','tail']
def invoke(name,m,seed,sec):
    def select(x):
        if x.startswith(('q/','u-')):return 'general'
        if x in TAGS:return 'modelwide'if p.l.META[name]['n']>512 else 'search'
        return BASE(x)
    p.select=select
    return start(name,m,seed,sec)
def market(label):
    import tempfile
    from prepare import canonical
    for v in p.inputs(label):
        h=v['id'];path=Path('inputs',h+'.txt');p.l.matrix(h)
        data=path.read_bytes()
        assert canonical(data)==(v['n'],v['r'],v['rref_sha256'])
        rows=data.decode().splitlines();nnz=sum(r.count('1')for r in rows)
        with tempfile.NamedTemporaryFile(mode='w',dir=path.parent,delete=False)as f:
            f.write('%%MatrixMarket matrix coordinate integer general\n')
            f.write(f"{len(rows)} {v['n']} {nnz}\n")
            for i,r in enumerate(rows,1):f.writelines(f"{i} {j} 1\n"for j,d in enumerate(r,1)if d=='1')
        Path(f.name).replace(path.with_suffix('.mtx'))
    print('all input signatures and ranks verified',label,flush=True)
def qa(label):
    import qdist
    from divfitplan import design,U
    cpus=sorted(os.sched_getaffinity(0));assert len(cpus)==1
    k=int(os.environ.get("SLURM_PROCID",0));n=int(os.environ.get("SLURM_NTASKS",1))
    inputs=p.inputs(label);M=design()
    qdist.equivalence(Path('inputs/small001.txt'))
    tests=[U,'degree','sd-0-14-4-50-0','rwAuto','QDistEvol','QDistRndMW',M['regular10'],M['part01'],*TAGS]
    R=sorted({h['family']for h in inputs})
    items=[max((a for a in inputs if a['family']==g),key=lambda a:(a['n'],a['k']))for g in R]
    for h in items[k::n]:
        for m in tests:
            e,c,t=invoke(h['id'],m,5625431,.48)
            assert e and e[0][0]<.48 and (t>=.48*.97 or p.optimum(h['id'],e[-1][1])),(h['id'],m,t)
            p.l.verify(h['id'],e)
        print('checked',h['id'],h['family'],len(tests),flush=True)
if __name__=="__main__":
    label=sys.argv[1]
    if len(sys.argv)>2:
        if sys.argv[2]=='materialize':market(label)
        elif sys.argv[2]=='qa':qa(label)
        else:raise ValueError(sys.argv)
    else:
        p.run=invoke;p.runall(label)
