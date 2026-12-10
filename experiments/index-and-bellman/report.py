"""Recheck witnesses and compare only completed, paired trials. Safe during a run."""
from collections import defaultdict, Counter
import statistics as stats
from run import *

dest=OUT/'report'
dest.mkdir(exist_ok=True)
records={}
counts=Counter()

def write(name,rows):
    path=dest/(name+'.csv')
    tmp=path.with_suffix('.%d.tmp'%os.getpid())
    with tmp.open('w',newline='') as stream:
        if rows:
            writer=csv.DictWriter(stream,fieldnames=rows[0].keys())
            writer.writeheader()
            writer.writerows(rows)
    tmp.replace(path)

def at(z,t):
    return min((w for time,w,ix in z['events'] if time<=t),default=None)

for path in sorted(OUT.glob('*/*/result.json')):
    z=json.loads(path.read_text())
    task=tuple(z['task'])
    stage,name,seed,method,model,seconds,steps=task
    for t,w,ix in z['events']:verify(name,w,ix)
    assert at(z,seconds or float('inf'))==z['best']
    assert task not in records
    records[task]=z
    counts[stage]+=1

missing=[]
for plan in sorted(OUT.glob('*.plan')):
    missing.extend(t for t in json.loads(plan.read_text()) if tuple(t) not in records)
save(dest/'missing.json',missing)
pairs=defaultdict(list)
def compare(section,method,baseline,metric,name,a,b):
    if a is not None and b is not None:
        pairs[section,method,baseline,metric].append((name,a-b))

projection=[]
for task,z in records.items():
    stage,name,seed,m,model,seconds,steps=task
    if stage!='projection':continue
    diag=z['diagnostic']
    fraction=diag[3]/(diag[2]*diag[6]) if len(diag)==7 and diag[2] else None
    projection.append(dict(code=name,seed=seed,method=m,weight=z['best'],retained=fraction,
                           bases=diag[0] if diag else None,empty=diag[4] if diag else None,
                           complete=diag[5] if diag else None))
    if m.startswith('idx:'):
        _,p,bits,q,b=m.split(':')
        controls=[m.replace('idx:','rand:'),'span','full:2','rwAuto','stern:4:8']
        if b=='0':controls.append(f'inter:{p}:{bits}:{q}')
        for control in controls:
            other=records.get((stage,name,seed,control,model,seconds,steps))
            if other:compare(META[name][0],m,control,'10s',name,z['best'],other['best'])
write('projection',projection)

cost_runs=defaultdict(list)
for task,z in records.items():
    if task[0]=='cost':cost_runs[task[1],task[2]].append(z)

evaluation_rows=[]
for task,z in records.items():
    stage,name,seed,m,model,seconds,steps=task
    if m!='net':continue
    path=Path(model)
    gpu=stage=='eval-gpu'
    parent=path.parent.parent if gpu else path.parent
    source,training_seed=parent.name.split('-')
    width=path.parent.name if gpu else '64'
    step=int(path.stem)
    split='same' if source==name else 'transfer'
    label=f'{stage}-{width}-{step}'
    cost=0 if not step else None
    train_best=None
    optimizer=None
    if gpu and step:
        info=json.loads(path.with_suffix('.json').read_text())
        cost=info['collection_seconds']+info['seconds']+info['startup_seconds']
        collection=records.get(('collect',source,int(training_seed),'collect','-',0,2050))
        if collection:train_best=collection['best']
    elif step:
        training=records.get(('train',source,int(training_seed),'train','-',0,32000))
        if training:
            _,cost,optimizer,train_best,_=next(c for c in training['checkpoints'] if c[0]==step)
    overall=z['best']
    if split=='same' and train_best is not None:overall=min(overall,train_best)
    timed_control=None
    if cost is not None:
        limit=cost+seconds
        options=[v for v in cost_runs[name,seed] if v['task'][5]>=limit]
        if options:timed_control=at(min(options,key=lambda v:v['task'][5]),limit)
    compare(split,label,'full:2','including training',name,overall,timed_control)
    baseline_tasks=[('hand',('eval-cpu',name,seed,'hand','-',seconds,0)),
                    ('full:2',('eval-cpu',name,seed,'full:2','-',seconds,0))]
    if step:baseline_tasks.append(('initial', (stage,name,seed,m,str(path.with_name('0.net')),seconds,0)))
    if gpu and width=='256':
        baseline_tasks.append(('gpu-64',(stage,name,seed,m,str(parent/'64'/path.name),seconds,0)))
    for control,other_task in baseline_tasks:
        other=records.get(other_task)
        if not other:continue
        compare(split,label,control,'10s',name,z['best'],other['best'])
        if other['fixed']:
            compare(split,label,control,'512 expansions',name,z['fixed'][1],other['fixed'][1])
    evaluation_rows.append(dict(split=split,source=source,training_seed=training_seed,code=name,
        seed=seed,method=label,weight=z['best'],fixed_weight=z['fixed'][1],fixed_seconds=z['fixed'][0],
        preparation_seconds=cost,replay_and_optimizer_seconds=optimizer,one_off_weight=overall,
        time_matched_pairs_weight=timed_control))
write('evaluation',evaluation_rows)
summary=[]
for (section,method,control,metric),values in sorted(pairs.items()):
    groups=defaultdict(list)
    for name,d in values:groups[name].append(d)
    diffs=[d for _,d in values]
    summary.append(dict(section=section,method=method,control=control,metric=metric,
        matrices=len(groups),pairs=len(diffs),wins=sum(d<0 for d in diffs),ties=diffs.count(0),
        losses=sum(d>0 for d in diffs),mean_delta=stats.mean(map(stats.mean,groups.values()))))
write('paired',summary)
print(dict(counts),'missing from started plans',len(missing),'tables',dest)
