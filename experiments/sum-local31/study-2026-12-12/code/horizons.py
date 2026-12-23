from pathlib import Path
import gzip,random,collections,sys,json
from launch import save,digest
def reproduce(label,source,methods,seconds,rngseed,source_ids=None,repeat=None):
    rows=json.load(open(source+'.json'));a=json.load(open('results/'+source+'/plan.json'))
    M=list(methods.values());assert len(set(M))==len(M) and set(M)<=set(a['groups'][0][2])
    if source_ids:rows=[h for h in rows if h['id'] in source_ids]
    f=Path(label+'.json')
    if f.exists():assert rows==json.loads(f.read_bytes())
    else:f.write_text(json.dumps(rows,indent=2)+'\n')
    seeds=sorted(set(r[1] for r in a['groups']))
    assert len(seeds)==3
    if repeat:seeds=seeds[:repeat]
    rng=random.Random(rngseed);F=collections.defaultdict(list)
    for r in rows:F[r['family']].append(r['id'])
    assert len(set(map(len,F.values())))==1
    for v in F.values():rng.shuffle(v)
    # Nested blocks each contain one matrix per generator family.
    groups=[]
    for j in range(len(rows)//len(F)):
        block=[[ids[j],s,rng.sample(M,len(M))]for ids in F.values()for s in seeds]
        rng.shuffle(block);groups.extend(block)
    path=Path('results',label,'plan.json');path.parent.mkdir(exist_ok=True,parents=True)
    obj=dict(groups=groups,seconds=seconds,rounds=0,shuffle_seed=rngseed,source=source,methods=methods)
    if path.exists():assert obj==json.loads(path.read_bytes())
    save(path,obj)
    print(label,len(rows),len(groups),len(groups)*len(M),'trajectories',len(groups)*len(M)*seconds/3600,'core-hours',digest(path))
