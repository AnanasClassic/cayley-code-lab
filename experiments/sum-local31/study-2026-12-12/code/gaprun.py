import subprocess,sys,time,os
from kumardata import *
def generator_file(n):
    v,d=generator(n);k=len(v)
    raw=' '.join(map(str,[n,k,d]+[(v[0]>>j)&((1<<k)-1)for j in range(0,n,k)]))+'\n'
    f=Path("inputs",f"kumar{n}.base")
    f.write_text(raw)
def run(n,exe):
    now=time.monotonic()
    p=subprocess.run([exe],input=Path("inputs",f"kumar{n}.base").read_text(),capture_output=True,text=True,timeout=400)
    assert p.returncode==0,(n,p.stderr)
    elapsed=time.monotonic()-now
    Path('logs',f'gsi{n}-gap.log').write_text(p.stdout)
    print(n,elapsed,p.stdout.splitlines()[-1],flush=True)
if __name__=="__main__":
    if len(sys.argv)==1:
        for n in NAMES:generator_file(n)
    else:
        for n in list(NAMES)[int(os.getenv('SLURM_PROCID',0))::int(os.getenv('SLURM_NTASKS',1))]:
            run(n,sys.argv[1])
