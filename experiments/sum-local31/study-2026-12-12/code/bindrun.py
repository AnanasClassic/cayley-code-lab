"""Assign one logical processor per rank, with a second barrier after binding.

The batch parent creates CW_PLACE anew using mktemp for each launch, including
a scheduler restart. No stale records from a prior launch can be consumed.
"""
import os,time,socket,sys
from pathlib import Path
rank=int(os.environ['SLURM_PROCID']);tasks=int(os.environ['SLURM_NTASKS'])
directory=Path(os.environ['CW_PLACE'])
assert directory.is_dir()
def share(key,text):
    names=[directory/(key+'-'+str(i))for i in range(tasks)]
    file=names[rank];tmp=file.with_suffix('.tmp')
    with tmp.open('x')as f:f.write(text)
    assert not file.exists()
    tmp.replace(file)
    until=time.monotonic()+70
    while not all(f.is_file() for f in names):
        if time.monotonic()>until:raise RuntimeError('missing task at '+key)
        time.sleep(.05)
    return [f.read_text() for f in names]
def assign(masks):
    taken={}
    def place(i,used):
        for j in masks[i]:
            if j in used:continue
            used.add(j)
            if j not in taken or place(taken[j],used):
                taken[j]=i
                return True
        return False
    for i in range(len(masks)):assert place(i,set()),(i,masks)
    return [next(j for j in taken if taken[j]==i)for i in range(len(masks))]
host=socket.gethostname();mask=sorted(os.sched_getaffinity(0))
assert set(share('host',host))=={host},'single node requested'
masks=[list(map(int,t.split(',')))for t in share('mask',','.join(map(str,mask)))]
chosen=assign(masks);cpu=chosen[rank]
assert cpu in mask
os.sched_setaffinity(0,{cpu})
actual=list(os.sched_getaffinity(0))
assert actual==[cpu]
got=[int(x)for x in share('bound',str(actual[0]))]
assert len(set(got))==tasks and got==chosen,(chosen,got)
if not rank:print('verified before search',host,tasks,'assignment',{j:i for i,j in enumerate(got)},flush=True)
os.execv(sys.executable,[sys.executable,'-u',*sys.argv[1:]])
