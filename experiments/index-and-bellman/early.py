"""Evaluate ready checkpoints with the same keys used by the full evaluation."""
from run import *
tasks=[]
for stage in ('cpu','gpu'):
    for task in evaluation(stage,0):
        _,name,seed,method,model,_,_=task
        if name!='fresh00' or seed!=8300:continue
        if method=='net' and not Path(model).is_file():continue
        tasks.append(task)
with ThreadPoolExecutor(int(os.environ['SLURM_CPUS_PER_TASK'])) as pool:
    if not all(pool.map(attempt,tasks)):raise SystemExit(1)
print(len(tasks),'verified early runs')
