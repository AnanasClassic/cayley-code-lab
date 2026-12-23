"""Independent, restartable disjoint exact searches. Exit status is mandatory."""
import sys,subprocess,os,time,json,socket,random
from pathlib import Path
from probe import aff
from exact_run import digest

def main(label,source,case,J,cap,rule,L,depth,nshards,low='0'):
    out=Path('results',label);out.mkdir(exist_ok=True,parents=True)
    file='qc/'+case+'.txt'
    exe='build/'+label
    rank,n,cpus=aff()
    total=int(nshards)
    meta=dict(h=digest(file),src=digest(source+'.cpp'),binary=digest(exe),tag=label)
    keys=list(range(total));random.Random(84155).shuffle(keys)
    for i in keys[rank::n]:
        path=out/f'{i:05}.json'
        cmd=[exe,file,J,cap,rule,low,L,depth,str(i),nshards]
        if path.exists():
            q=json.loads(path.read_bytes())
            assert q['h']==meta['h'] and q['src']==meta['src'] and cmd==q['cmd']
            continue
        t=time.monotonic()
        q=subprocess.run(cmd,capture_output=True,text=True,check=True)
        w=time.monotonic()-t
        v=q.stdout.splitlines()[-1].split()
        assert len(v)==13 and v[0] in ('EXCLUDED','WORD') and v[1:8]==[cap,low,L,rule,depth,str(i),nshards] and not q.stderr,(v,cmd,q.stderr)
        tmp=path.with_suffix('.partial')
        tmp.write_text(json.dumps(dict(**meta,cmd=cmd,output=q.stdout,wall=w,job=os.getenv('SLURM_JOB_ID'),rank=rank,cpu=cpus,host=socket.gethostname()))+'\n')
        tmp.replace(path)
        print(i,v[0],v[8],v[9],v[-2],round(w,4),flush=True)
if __name__=='__main__':main(*sys.argv[1:])
