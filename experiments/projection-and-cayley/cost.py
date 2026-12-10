"""Charge preparation once, then spend five cumulative seconds across held anchors."""
import csv,math,sys
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from mentor import run
from common3 import *

def controls(index):
    source,seed=[(n,s) for s in [417,923] for n in ['QR200','fresh00','fresh01']][index]
    target=dict(QR200='fresh06',fresh00='fresh04',fresh01='fresh05')[source]
    root=OUT/'models'/f'{source}-{seed}'
    times=[json.loads(f.read_text()) for f in root.glob('*/*/done.json')]
    if len(times)!=8:raise ValueError('incomplete training')
    seconds=math.ceil(max(v['seconds']+v['warm_seconds'] for v in times))+7
    plan=[['cost',name,'full',2,0,0,26000+index*3+rep,seconds,16]
          for name in [source,target] for rep in range(3)]
    save(OUT/f'cost-{index}.plan',plan)
    with ThreadPoolExecutor(6) as pool:
        if not all(pool.map(lambda task:retry(run,task),plan)):raise RuntimeError('cost control failed')

def summarize():
    controls_by_code=defaultdict(list)
    for path in (OUT/'cost').glob('*.json'):
        z=json.loads(path.read_text())
        name=z['task'][1]
        for _,ix in z['events']:verify(name,ix)
        controls_by_code[name].append(z)
    groups=defaultdict(list)
    for path in (OUT/'beam').glob('*.json'):
        z=json.loads(path.read_text())
        n,anchor,kind,model,width,depth=z['task']
        groups[n,kind,model].append(z)
    rows=[]
    for (name,kind,model),runs in sorted(groups.items()):
        if len(runs)!=20:continue
        prep=runs[0]['prepare_seconds']
        elapsed=0
        search_best=999
        for z in sorted(runs,key=lambda v:v['anchor_index']):
            for e in z['events']:
                if elapsed+e['t']<=5:search_best=min(search_best,verify(name,e['ix']))
            elapsed+=z['seconds']
            if elapsed>=5:break
        training_best=999
        if model.endswith('.pt') and model!='historical.pt':
            path=Path(model)
            source=path.parents[2].name.split('-')[0]
            if source==name and path.parent.name=='own':
                for f in path.parent.glob('paths-*.json'):
                    if int(f.stem.split('-')[1])>=int(path.stem):continue
                    for z in json.loads(f.read_text()):
                        for e in z['events']:training_best=min(training_best,verify(name,e['ix']))
        overall=min(search_best,training_best)
        matched=[]
        if prep is not None:
            for z in controls_by_code[name]:
                if z['task'][6]>=prep+5:
                    matched.append(min(len(ix) for t,ix in z['events'] if t<=prep+5))
        rows.append(dict(code=name,method=kind,model=model,preparation=prep,seconds_used=min(elapsed,5),
                         search=search_best if search_best<999 else None,
                         including_training=overall if overall<999 else None,
                         matched_pair_runs=len(matched),mean_pairs=sum(matched)/len(matched) if matched else None))
    dest=OUT/'report'/'cost.csv'
    dest.parent.mkdir(exist_ok=True)
    if rows:
        with dest.with_suffix('.tmp').open('w',newline='') as f:
            writer=csv.DictWriter(f,fieldnames=rows[0])
            writer.writeheader()
            writer.writerows(rows)
        dest.with_suffix('.tmp').replace(dest)
    print('cost rows',len(rows),'control runs',sum(map(len,controls_by_code.values())))
    if '--final' in sys.argv and (len(rows)!=307 or sum(map(len,controls_by_code.values()))!=36):
        raise SystemExit('incomplete cost comparison')

if __name__=='__main__':
    if sys.argv[1]=='summary':summarize()
    else:controls(int(sys.argv[1]))
