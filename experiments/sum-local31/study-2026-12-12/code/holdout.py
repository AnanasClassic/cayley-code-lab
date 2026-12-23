"""Frozen inputs and plans. Requires data.py output and the tune pilot p2."""
from pathlib import Path
import math,random,json,hashlib,statistics,collections
import prepare as io
from make_exact import lifted
from test_exact import simple
LENS=[240,304,368,432,496]
DIMS=[(n,n*t//8)for n in LENS for t in (3,4,5)]
SD='sd-0-14-4-50-0'; SA='sa-0-14-4-50-0'; SUM='sum-0-15-4'; MLP='mlp-0-15-4'
CORE=[SD,SUM,SA,MLP,'chain-0-15-4','packed12','shift5-8']
EXTERNAL=['rw1','rwAuto','QDistRndMW','QDistEvol']
METHODS=CORE+['stern12','dumer4','native-pair12','z_'+SD]+EXTERNAL
TRANSFER=CORE+['stern12','dumer4','native-pair12']+EXTERNAL
def add():
    path=Path('manifest.json');base=json.loads(path.read_text())
    a=[v for v in base if v['stage']not in ('blind','long60','structured')]
    old=set(Path('source/old-rref.txt').read_text().split())|{z['rref_sha256']for z in json.loads(Path('source/old.json').read_text())}
    def add_case(name,raw,stage,family,sd,t,kind):
        io.write_case(a,name,raw,stage,family,str(sd),t,kind)
        assert a[-1]['rref_sha256']not in old
    for stage,num,init in [('blind',6,3130055290),('long60',2,3162408140)]:
        for i,(n,k) in enumerate(DIMS*num):
            sd=init+i
            add_case(f'{stage}{i:03d}',io.random_data(n,k,sd),stage,'dense',sd,io.dense_target(n,k),'GV4')
    goal={}
    for i,r in enumerate([127,159,191,223,239,251]*2):
        seed=3188961230+i;rng=random.Random(seed)
        u=rng.getrandbits(r);v=f'{u:0{r}b}'
        raw=''.join('0'*j+'1'+'0'*(r-1-j)+v[r-j:]+v[:r-j]+'\n' for j in range(r)).encode()
        add_case(f'dc{i:02d}',raw,'structured','double-circulant',seed,io.dense_target(2*r,r),'GV4')
    for i,n in enumerate([256,320,384,448,480,496]*2):
        seed=3200033100+i;rng=random.Random(seed);d=io.dense_target(n,n//2)-6
        cols=sorted(rng.sample(range(n),d));xz=sum(1<<j for j in cols)
        while True:
            rows=[]
            for _ in range(n//2):
                v=rng.getrandbits(n)
                if (v&xz).bit_count()%2:v^=1<<cols[0]
                rows.append(f'{v:0{n}b}'[::-1])
            raw=('\n'.join(rows)+'\n').encode()
            if io.canonical(raw)[1]==n//2:break
        assert not any((int(r[::-1],2)&xz).bit_count()%2 for r in rows)
        name=f'embed{i:02d}';goal[name]=[i+1 for i in cols]
        add_case(name,raw,'structured','planted',seed,d,'bound')
    for i,z in enumerate([37,41,43,47,53,61]*2):
        seed=3231870010+i;rng=random.Random(seed)
        E=[[0]*8]
        while len(E)<4:
            v=[0]+rng.sample(range(1,z),7)
            if simple(E+[v],z):E.append(v)
        raw=lifted(E,z)
        n,r,_=io.canonical(raw)
        add_case(f'lift{i:02d}',raw,'structured','QC(4,8)',seed,io.dense_target(n,n-r),'GV4')
    Path('tables/embedded.json').write_text(json.dumps(goal,indent=2)+'\n')
    path.write_text(json.dumps(a,indent=2)+'\n')
    print(len(a),'RREF-distinct codes',collections.Counter(z['stage']for z in a))
def plans():
    from pilot import make,names,META
    from stats import data,weight
    p,d=data('p2');tunes=collections.defaultdict(list)
    for r in d:
        if r['method']==SUM:
            h=META[r['name']];tunes[h['n'],h['k']].append(weight(r,2))
    ts={}
    for n,k in DIMS:
        near=min(tunes,key=lambda nk:(max(0.,abs(k/n-nk[1]/nk[0])-.02),abs(n-nk[0]),nk))
        ts[f'{n}-{k}']=dict(near=near,target=math.ceil(statistics.median(tunes[near])))
    Path('tables/thresholds.json').write_text(json.dumps(ts,indent=2)+'\n')
    make('blind',names('blind'),range(56110111,56110114),METHODS,4,81441092)
    make('long60',names('long60'),range(66107111,66107114),CORE,60,81569365)
    make('other',names('structured'),range(73407111,73407114),TRANSFER,4,81602653)
    make('catalog',names('public'),range(78407111,78407114),TRANSFER,4,81736533)
if __name__=="__main__":add();plans()
