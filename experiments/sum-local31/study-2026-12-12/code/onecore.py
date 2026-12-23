"""Log and check the CPU binding supplied by the scheduler before the timers start."""
import os,time,socket,sys
from pathlib import Path
rank=int(os.environ['SLURM_PROCID']);tasks=int(os.environ['SLURM_NTASKS'])
directory=Path('logs','placement-'+os.environ['SLURM_JOB_ID'])
directory.mkdir(exist_ok=True)
mask=sorted(os.sched_getaffinity(0))
log=directory/str(rank)
log.with_suffix('.tmp').write_text(','.join(map(str,mask)));log.with_suffix('.tmp').replace(log)
until=time.monotonic()+25
while not all((directory/str(i)).is_file()for i in range(tasks)):
    if time.monotonic()>until:raise RuntimeError('missing task')
    time.sleep(.05)
masks=[[int(x)for x in (directory/str(i)).read_text().strip().split(',')]for i in range(tasks)]
selection={}
def place(i,used):
    for j in masks[i]:
        if j in used:continue
        used.add(j)
        if j not in selection or place(selection[j],used):
            selection[j]=i
            return True
    return False
for i in range(tasks):assert place(i,set()),masks
cpu=next(j for j in selection if selection[j]==rank)
if not rank: print('masks',masks,'assignment',selection,flush=True)
os.sched_setaffinity(0,{cpu})
assert list(os.sched_getaffinity(0))==[cpu]
os.execv(sys.executable,[sys.executable,'-u',*sys.argv[1:]])
