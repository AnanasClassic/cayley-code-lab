"""Kernel-only controls. Same selected coordinates, hash and query implementation."""
import json,hashlib,subprocess,os,sys,tempfile,random,collections,socket,gzip,math,operator,functools,time
from pathlib import Path
from prepare import digest
from coveraudit import gen,rank
from panels import random_rows,rawtext
from fourplan import plans,counts
KEYS='m c tail even t mode p B l builds probes encounters matches tests peak updates d wall cpu reps'.split()
def query(U,t,param,emit):
    d,p,b,l,*steps=param
    return ' '.join(map(str,[len(U),t,d,p,b,l,emit,*U,*steps]))
def run(exe,H,seed,commands,min_ms,maxrep):
    cmd=[str(exe),str(H),str(seed),str(min_ms*.001),str(maxrep)]
    p=subprocess.run(cmd,input='\n'.join(commands)+'\n',capture_output=True,text=True,timeout=380)
    if p.returncode:raise ValueError((cmd,p.stderr[-400:],p.stdout[-480:]))
    rec=[];items=[]
    for line in p.stdout.splitlines():
        vals=line.split()
        if vals[0]=='X':items.append(int(vals[1][::-1],2));continue
        assert vals[0]=='Y'
        row={k:float(u)if k in('wall','cpu')else int(u)for k,u in zip(KEYS,vals[1:])}
        row['word']=list(map(int,vals[len(KEYS)+1:]))
        if items:row['items']=items;items=[]
        rec.append(row)
    assert len(rec)==len(commands)and not items
    return rec
def positions(columns,k,c,rng):
    order=list(range(len(columns)));rng.shuffle(order)
    used={};U=[];rest=[]
    for i in order:
        x=columns[i]
        while x:
            j=x.bit_length()
            if j in used:x^=used[j]
            else:
                used[j]=x;U.append(i);break
        if not x:rest.append(i)
    assert len(U)==k and len(rest)>=c
    U+=rest[:c];rng.shuffle(U)
    return U
def safety(R,n,h,k,v,U,t,param,ref=None):
    value=R['d'];word=R['word'];a,b,p=counts(len(U),t,param)
    assert (R['builds'],R['probes'],R['peak'])==(a,b,p)
    assert R['t']==t and R['m']==len(U)and tuple(param[:4])==(R['mode'],R['p'],R['B'],R['l'])
    assert R['reps']>=1 and R['wall']>=0 and R['cpu']>=0
    if ref is None:assert R['cpu']>0 and R['wall']>0
    s=rank(v[x]for x in U)
    even=int(not functools.reduce(operator.xor,(v[x]for x in U),0))
    assert (R['tail'],R['c'],R['even'])==(k-s,len(U)-s,even)
    assert R['matches']>=0 and R['tests']==R['matches']*(1<<(k-s))
    if ref is not None:
        if R['mode']==12:assert ref<=R['matches']<=ref*6
        elif R['mode']in(1,2):assert ref<=R['matches']<=ref*(t if R['mode']==1 else len(U))
        else:assert R['matches']==ref
    assert R['updates']%R['reps']==0
    if word:
        assert t<=value==len(set(word))==len(word)<=n and 1<=min(word)<=max(word)<=n
        x=sum(1<<(j-1)for j in word)
        assert not any((x&z).bit_count()%2 for z in h)
        assert len(set(j-1 for j in word)&set(U))==t
    else:assert value==n+1 and not R['tests']
def test(exe,num=110):
    rng=random.Random(3941539);runs=words=unique=0;D=collections.Counter()
    with tempfile.TemporaryDirectory(dir='build')as folder:
        f=Path(folder,'H')
        for j in range(num):
            n=rng.choice([14,18,20,23,27,33,51,79,91]);k=rng.randint(3,13)
            h=random_rows(n,k,rng)
            if j%6==1:h.append((1<<n)-1)
            raw=rawtext(n,h);f.write_bytes(raw);n,h,g,v=gen(raw);k=len(g)
            m=rng.randint(max(6,k),min(21,n));U=rng.sample(range(n),m)
            mask=sum(1<<i for i in U)
            oracle=collections.defaultdict(set);x=0
            for i in range(1,1<<k):
                x^=g[(i&-i).bit_length()-1];oracle[(x&mask).bit_count()].add(x)
            even=not functools.reduce(operator.xor,(v[x]for x in U),0)
            cmds=[];modes=[]
            for t in [4]:
                if even and t%2:continue
                for tag,z in plans(m,t).items():
                    cmds.append(query(U,t,z,1));modes.append((tag,t,z));D[tag]+=1
            for r,(tag,t,z)in zip(run(exe,f,j+3154,cmds,0,1),modes):
                vals=r.get('items',[])
                assert set(vals)==oracle[t],(m,t,tag,z)
                if tag not in('seven',):assert len(vals)==len(set(vals))
                safety(r,n,h,k,v,U,t,z,len(oracle[t])//(1<<(k-rank(v[q]for q in U))))
                runs+=1;words+=len(vals);unique+=len(oracle[t])
    print('small tests',num,runs,words,unique,D)
def generate():
    label='fourtest';root=Path('results',label);root.mkdir(parents=True,exist_ok=True)
    meta=json.load(open('xhold.json'))
    cases=[v for v in meta if int(v['id'][-3:])in (4,5,9,13,16,19)]
    rng=random.Random(672994033);allgroups=[]
    for H in cases:
        n,h,g,v=gen(Path('inputs',H['id']+'.txt').read_bytes());k=len(g)
        for seed,offset in [(8531125,0)]:
            views=[]
            for c in [4,8,12,16,20]:
                t=4
                U=positions(v,k,c,rng)
                while (t&1)and not functools.reduce(operator.xor,(v[x]for x in U),0):
                    U=positions(v,k,c,rng)
                q=plans(len(U),t);assert len(q)==10,(len(U),t,q)
                assert sum(counts(len(U),t,z)[2]>5000000 for z in q.values())==0
                views.append(dict(U=U,t=t,c=c,rules=q))
            schedule=[]
            for attempt in range(3):
                compilers=['native','scalar'];rng.shuffle(compilers)
                for build in compilers:
                    order=[[i,m]for i,w in enumerate(views)for m in w['rules']]
                    rng.shuffle(order);schedule.append([attempt,build,order])
            allgroups.append(dict(name=H['id'],seed=seed,views=views,schedule=schedule))
    rng.shuffle(allgroups)
    plan=dict(cases=cases,groups=allgroups,min_ms=8,maxrep=4000)
    f=root/'plan.json';s=json.dumps(plan,separators=(',',':'))+'\n'
    if f.exists():assert f.read_text()==s
    f.write_text(s)
    print(len(cases),'H',len(allgroups),'groups',len(allgroups)*5,'layers',len(allgroups)*5*10*3*2,'measurements',digest(s.encode()))
def execute():
    folder=Path('results/fourtest');p=json.load(open(folder/'plan.json'));H={x['id']:x for x in p['cases']}
    rank0=int(os.getenv('SLURM_PROCID',0));nt=int(os.getenv('SLURM_NTASKS',1))
    cpu=sorted(os.sched_getaffinity(0));assert len(cpu)==1
    binaries={key:Path(os.environ['BINDIR'],'jf_'+key)for key in ('native','scalar')}
    host=dict(host=socket.gethostname(),cpu=cpu,slurm=os.getenv('SLURM_JOB_ID'),rank=rank0,
              programs={k:digest(f.read_bytes())for k,f in binaries.items()})
    for j in range(rank0,len(p['groups']),nt):
        f=folder/f'{j:05d}.json.gz'
        if f.exists():continue
        a=p['groups'][j];name=a['name'];path=Path('inputs',name+'.txt')
        raw=path.read_bytes();assert digest(raw)==H[name]['sha']
        n,h,g,v=gen(raw);k=len(g);views=a['views'];systems={};ans={};R=[]
        for i,key,order in a['schedule']:
            cmd=[query(views[t]['U'],views[t]['t'],views[t]['rules'][m],0)for t,m in order]
            rows=run(binaries[key],path,a['seed'],cmd,p['min_ms'],p['maxrep'])
            for (idx,tag),r in zip(order,rows):
                w=views[idx]
                safety(r,n,h,k,v,w['U'],w['t'],w['rules'][tag])
                assert ans.setdefault(idx,r['d'])==r['d']
                timing=['wall','cpu','reps','updates']
                sig=tuple(r[q]for q in KEYS if q not in timing)+(tuple(r['word']),)
                assert systems.setdefault((idx,tag),sig)==sig
            R.append(rows)
        pack=dict(**host,name=name,seed=a['seed'],rows=R)
        temp=f.with_suffix('.tmp')
        temp.write_bytes(gzip.compress(json.dumps(pack,separators=(',',':')).encode(),compresslevel=4));temp.replace(f)
        print(j,name,a['seed'],ans,flush=True)
if __name__=='__main__':
    if sys.argv[1]=='generate':generate()
    elif sys.argv[1]=='test':test(*sys.argv[2:3],int(sys.argv[3])if len(sys.argv)>3 else 110)
    else:execute()
