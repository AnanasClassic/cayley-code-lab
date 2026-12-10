"""Revalidate all found words. Summaries can also be generated mid-run."""
import csv,statistics as st,sys
from collections import defaultdict,Counter
from mentor import tasks as mentor_tasks
from common3 import *
dest=OUT/'report'
dest.mkdir(exist_ok=True)
missing=[]
def write(name,rows):
    path=dest/(name+'.csv')
    tmp=path.with_suffix('.%d.tmp'%os.getpid())
    with tmp.open('w',newline='') as stream:
        if rows:
            writer=csv.DictWriter(stream,fieldnames=rows[0])
            writer.writeheader()
            writer.writerows(rows)
    tmp.replace(path)

def read_task(folder,task):
    path=OUT/folder/(key(task)+'.json')
    if not path.exists():
        missing.append(task)
        return None
    record=json.loads(path.read_text())
    assert record['task']==task
    return record

def mean(xs):
    values=[x for x in xs if x is not None]
    return st.mean(values) if values else None

def reduce_rows(rows,keys,metrics):
    groups=defaultdict(list)
    for row in rows:groups[tuple(row[k] for k in keys)].append(row)
    result=[]
    for group,items in sorted(groups.items()):
        obj=dict(zip(keys,group))
        obj['runs']=len(items)
        obj['matrices']=len(set(item['name'] for item in items))
        for m in metrics:
            vals=[x[m] for x in items if x[m] is not None]
            obj[m]=mean(vals)
            obj[m+'_n']=len(vals)
        result.append(obj)
    return result

audit=[];large=[]
for stage in ['audit','rank-audit','mentor','rank-mentor']:
    for task in mentor_tasks(stage):
        z=read_task(stage,task)
        if z is None:continue
        _,name,rule,p,l,q,seed,seconds,cap=task
        for t,ix in z['events']:verify(name,ix)
        assert z['best']==min(len(ix) for t,ix in z['events'] if not seconds or t<=seconds)
        if 'order_word' in z:verify(name,z['order_word'])
        base=dict(name=name,family=META.get(name,['Synthetic'])[0],seed=seed,rule=rule,p=p,l=l,q=q)
        if 'audit' in z:
            a=z['audit']
            open_case=z['initial']>a['truth']
            audit.append(dict(**base,**a,initial=z['initial'],open_case=int(open_case),
                retained=a['kept']/a['k'],hit=int(a['span']==a['truth']),
                hit_open=int(a['span']==a['truth']) if open_case else None,
                hit_order=int(a['order_span']==a['order_truth']) if a['order_truth']<z['initial'] else None))
        else:
            bases,complete,eligible,kept,checked=z.get('counts',[None]*5)
            large.append(dict(**base,weight=z['best'],initial=z.get('initial'),bases=bases,complete=complete,
                mean_kept=kept/complete if complete else None,checked=checked,
                order_weight=len(z['order_word']) if 'order_word' in z else None))
write('audit-runs',audit)
write('search-runs',large)
keys=['family','rule','p','l','q']
write('audit',reduce_rows(audit,keys,['retained','hit','hit_open','hit_order']))
write('search',reduce_rows(large,keys,['weight','order_weight','mean_kept','bases']))
paired=defaultdict(list)
def pair(group,method,control,metric,name,a,b):
    if a is not None and b is not None:
        paired[group,method,control,metric].append((name,a-b))

index={(v['name'],v['seed'],v['rule'],v['p'],v['l'],v['q']):v for v in large}
for (n,seed,m,p,l,q),v in index.items():
    label=f'{m}/{p}/{l}/{q}'
    for control in [('full',2,0,0),('full',p,0,0),('rwAuto',2,0,0),('stern',4,0,0),
                    ('random',p,l,q),('fixed',p,l,q),('soft',p,l,q),('basic',p,l,q),('basic-order',p,l,q)]:
        other=index.get((n,seed,*control))
        if other is None or other is v:continue
        tag='/'.join(map(str,control))
        pair(v['family'],label,tag,'5s',n,v['weight'],other['weight'])

def check_path(z):
    name=z['name']
    for group in ['events','direct']:
        for event in z[group]:
            verify(name,event['ix'])
            assert z['anchor'] in event['ix']
    if z['path_word']:
        verify(name,z['path_word'])
        assert z['anchor'] in z['path_word']

def weight(events,deadline):
    return min((len(e['ix']) for e in events if e['t']<=deadline),default=None)

beam=[];training=[]
for path in sorted((OUT/'models').glob('*/*/*/done.json')):
    info=json.loads(path.read_text())
    info['best_training_word']=None
    for log in sorted(path.parent.glob('paths-*.json')):
        for z in json.loads(log.read_text()):
            check_path(z)
            assert z['anchor_index']<80
            info['best_training_word']=min(info['best_training_word'] or 999,len(z['events'][-1]['ix']))
    training.append(info)
write('training',training)
for label in ['base']+[str(i) for i in range(6)]:
    path=OUT/f'beam-{label}.plan'
    if not path.exists():
        missing.append(['plan',label])
        continue
    for task in json.loads(path.read_text()):
        z=read_task('beam',task)
        if z is None:continue
        check_path(z)
        n,a,method,model,width,depth=task
        assert a>=80
        source=n;seed=0;mode=method;step=0
        if model=='historical.pt':mode='historical'
        elif model!='-':
            folder,kind,mode,file=Path(model).parts[-4:]
            source,seed=folder.split('-')
            seed=int(seed)
            step=int(Path(file).stem)
        beam.append(dict(name=n,anchor=a,source=source,seed=seed,kind=method,mode=mode,step=step,
             split='base' if not seed else ('same' if n==source else 'transfer'),
             weight=len(z['events'][-1]['ix']),direct=len(z['direct'][-1]['ix']),
             one_second=weight(z['events'],1),five_seconds=weight(z['events'],5),
             path_weight=len(z['path_word']) if z['path_word'] else None,path_found=int(z['path_word'] is not None),seconds=z['seconds'],scored=z['scored'],
             preparation=z['prepare_seconds']))
write('beam-runs',beam)
write('beam',reduce_rows(beam,['name','source','kind','mode','step'],['weight','direct','one_second','five_seconds','path_found','path_weight','seconds','scored','preparation']))
index={(v['name'],v['anchor'],v['seed'],v['kind'],v['mode'],v['step']):v for v in beam}
for (n,a,seed,kind,mode,step),v in index.items():
    controls=[(0,b,b,0) for b in ['B0','B1','B2']]+[(0,'raw','historical',0)]
    if seed:
        controls.extend([(seed,kind,'warm',8000),(seed,kind,'walk',step),(seed,kind,'td',step),(seed,'raw',mode,step)])
    for c in controls:
        other=index.get((n,a,*c))
        if other is None or other is v:continue
        for metric in ['weight','direct','one_second','five_seconds']:
            pair(v['split']+'/'+n,f'{kind}/{mode}/{step}','/'.join(map(str,c[1:])),metric,n,v[metric],other[metric])
summary=[]
for (group,m,b,metric),values in sorted(paired.items()):
    by_name=defaultdict(list)
    for n,d in values:by_name[n].append(d)
    diffs=[v for _,v in values]
    summary.append(dict(group=group,method=m,control=b,metric=metric,matrices=len(by_name),pairs=len(diffs),
                        wins=sum(x<0 for x in diffs),ties=diffs.count(0),losses=sum(x>0 for x in diffs),
                        mean_delta=mean([mean(x) for x in by_name.values()])))
write('paired',summary)
save(dest/'missing.json',missing)
print('audit',len(audit),'timed',len(large),'training stages',len(training),'beam',len(beam),'missing',len(missing))
if '--final' in sys.argv and (missing or len(training)!=48 or len(beam)!=6140):
    raise SystemExit('Incomplete series, inspect missing.json and Slurm logs')
