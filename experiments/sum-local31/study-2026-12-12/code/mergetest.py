"""Matched geometry, memory constraints and entry checks for variable joins."""
from sweeptest import query,KEYS,positions,random_rows,rawtext,gen,rank,digest
from sweepplan import plans,counts
from pathlib import Path
import collections,math,random,itertools,operator,functools,sys,os,gzip,subprocess
import json,tempfile,socket
from math import comb
from joinprice import valid
from cutlib import exact
from panels import build as panelbuild
BASE={'parity':30,'one':31,'vol':32,'three':33,'union':34,'incremental':35,'uniform':36,'priced':37,'auto':38}
def rules(m,t):
    p=plans(m,t)
    ans={k:z for k,z in p.items()if k in ('sweep-faces','sweep-path','sweep-fixed','path')}
    ans.update({k:(v,0,0,0)for k,v in BASE.items()})
    return ans
def run(exe,H,seed,commands,min_ms,maxrep):
    cmd=[str(exe),str(H),str(seed),str(min_ms*.001),str(maxrep)]
    p=subprocess.run(cmd,input='\n'.join(commands)+'\n',capture_output=True,text=True,timeout=490)
    if p.returncode:raise ValueError((cmd,p.stderr[-450:],p.stdout[-500:]))
    rec=[];items=[];plan=None
    for line in p.stdout.splitlines():
        vals=line.split()
        if vals[0]=='X':items.append(int(vals[1][::-1],2));continue
        if vals[0]=='A':
            assert not plan
            plan=list(map(int,vals[1:4]))+list(map(float,vals[4:6]))+list(map(int,vals[6:]));continue
        assert vals[0]=='Y'
        row={k:float(u)if k in('wall','cpu')else int(u)for k,u in zip(KEYS,vals[1:])}
        row['word']=list(map(int,vals[len(KEYS)+1:]))
        if items:row['items']=items;items=[]
        if plan:row['plan']=plan;plan=None
        assert ('plan'in row)==(row['mode']>=30)
        rec.append(row)
    assert len(rec)==len(commands)and not items and not plan
    return rec
def collapse(cols,s,t,even):
    copies=collections.Counter(cols);copies.pop(0,None)
    a=[1]+[0]*t
    for h in copies.values():
        for i in range(t,h-1,-1):a[i]+=a[i-h]
    q=len(copies)-s-int(even and any(h%2 for h in copies.values()))
    assert q>=0
    return len(copies),q,(0 if even and t%2 else a[t]/2**q)
def trace(m,t,b,w,maxrec=5000000):
    assert len(b)==t and len(w)==t-1 and b[0]==m-t+1 and b[-1]==0
    B=Q=card=peak=hist=joins=0
    for j,(x,y,r)in enumerate(zip(b,b[1:],w),1):
        assert x>=y and 0<=r<=3
        if not x or y==m-t+1:continue
        assert max(j,t-j)<=8
        s=j+x-1;v=m-j-y
        card+=valid(m,j,t-j,s,v)
        l,p=comb(s,j),comb(v,t-j)
        if r&1:l,p=p,l
        assert l<=maxrec
        B+=l;Q+=p;peak=max(peak,l)
        hist+=int(r>=2);joins+=1
    assert card==comb(m,t)
    return B,Q,peak,hist,joins
def safety(R,n,h,k,v,U,t,z,ref=None):
    value=R['d'];word=R['word'];m=len(U);mode=R['mode']
    assert R['t']==t and R['m']==m and tuple(z[:4])==(mode,R['p'],R['B'],R['l'])
    assert R['reps']>=1 and R['wall']>=0 and R['cpu']>=0
    cols=[v[x]for x in U];s=rank(cols)
    even=int(not functools.reduce(operator.xor,cols,0))
    assert (R['tail'],R['c'],R['even'])==(k-s,m-s,even)and not(even and t%2)
    if mode>=30:
        manual,atoms,residual,pred,ns,*parts=R['plan'];b=parts[:t];w=parts[t:]
        if not manual and mode not in(36,39,40,41):
            e,x,p=collapse(cols,s,t,even)
            assert atoms==e and residual==x and math.isclose(pred,p,rel_tol=1e-10)
        else:
            assert atoms==m and residual==m-s-even and math.isclose(pred,comb(m,t)/2**residual,rel_tol=1e-10)
        if manual:
            assert manual in(23,25) and mode in (30,38)
            a,b,p=counts(m,t,(manual,(t+1)//2 if manual==23 else 100,m//2 if manual==23 else 5000000,0))
        else:
            a,b,p,hist,num=trace(m,t,b,w)
            assert ns>0 and ns<1e55
            if mode==31:assert num==1
            if mode==33:assert num<=3
            if mode==35:assert not hist
            if mode==39 and m>=2*t and t<=8:assert a+b==exact(m,t)[1]
    else:a,b,p=counts(m,t,z)
    assert (R['builds'],R['probes'],R['peak'])==(a,b,p)
    assert R['matches']>=0 and R['tests']==R['matches']*(1<<(k-s))
    if ref is not None:assert R['matches']==ref
    assert R['updates']%R['reps']==0
    if word:
        assert t<=value==len(set(word))==len(word)<=n and 1<=min(word)<=max(word)<=n
        x=sum(1<<(j-1)for j in word)
        assert not any((x&z).bit_count()%2 for z in h)
        assert len(set(j-1 for j in word)&set(U))==t
    else:assert value==n+1 and not R['tests']
def test(exe,num=110):
    rng=random.Random(231845223);runs=words=0;D=collections.Counter()
    with tempfile.TemporaryDirectory(dir='build')as folder:
        f=Path(folder,'H')
        for j in range(num):
            n=rng.choice([14,18,20,23,27,33,51,79,91]);k=rng.randint(3,13)
            h=random_rows(n,k,rng)
            if j%6==1:h.append((1<<n)-1)
            if j%6==2:h.extend([1^(1<<i)for i in range(1,4)])
            if j%6==3:h.append(1)
            raw=rawtext(n,h);f.write_bytes(raw);n,h,g,v=gen(raw);k=len(g)
            if not k:continue
            m=rng.randint(max(6,k),min(21,n));U=rng.sample(range(n),m)
            mask=sum(1<<i for i in U)
            oracle=collections.defaultdict(set);x=0
            for i in range(1,1<<k):
                x^=g[(i&-i).bit_length()-1];oracle[(x&mask).bit_count()].add(x)
            even=not functools.reduce(operator.xor,(v[x]for x in U),0)
            cmds=[];modes=[]
            for t in range(2,min(16,m)+1):
                if even and t%2:continue
                for mode in range(30,42):
                    z=(mode,0,0,0);cmds.append(query(U,t,z,1));modes.append((mode,t,z));D[mode]+=1
            for r,(tag,t,z)in zip(run(exe,f,j+3154,cmds,0,1),modes):
                vals=r.get('items',[])
                assert set(vals)==oracle[t] and len(vals)==len(set(vals)),(m,t,tag,z)
                safety(r,n,h,k,v,U,t,z,len(oracle[t])//(1<<(k-rank(v[q]for q in U))))
                runs+=1;words+=len(vals)
    print('small tests',num,runs,words,D)
def generate(label):
    root=Path('results',label);root.mkdir(parents=True,exist_ok=True)
    if label=='mergedev':
        p=json.loads(Path('results/sweeptest/plan.json').read_bytes())
        groups=p['groups'];cases=p['cases'];builds=['native']
        rng=random.Random(27424631)
    else:
        raise ValueError(label)
    ctr=collections.Counter()
    for a in groups:
        for w in a['views']:
            t=w['t'];m=len(w['U'])
            w['rules']=rules(m,t);ctr[len(w['rules'])]+=1
        schedule=[]
        for i in range(3):
            systems=builds[:];rng.shuffle(systems)
            for compiler in systems:
                order=[[idx,k]for idx,w in enumerate(a['views'])for k in w['rules']]
                rng.shuffle(order);schedule.append([i,compiler,order])
        a['schedule']=schedule
    rng.shuffle(groups)
    plan=dict(cases=cases,groups=groups,min_ms=8,maxrep=350,builds=builds)
    f=root/'plan.json';s=json.dumps(plan,separators=(',',':'))+'\n'
    if f.exists():assert f.read_text()==s
    f.write_text(s)
    print(label,len(cases),'H',len(groups),'groups',ctr,digest(s.encode()))
def execute(label):
    folder=Path('results',label);p=json.load(open(folder/'plan.json'));H={x['id']:x for x in p['cases']}
    rank0=int(os.getenv('SLURM_PROCID',0));nt=int(os.getenv('SLURM_NTASKS',1))
    cpu=sorted(os.sched_getaffinity(0));assert len(cpu)==1
    binaries={key:Path(os.environ['BINDIR'],'jf_'+key)for key in p['builds']}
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
                sig=tuple(r[q]for q in KEYS if q not in timing)+(tuple(r['word']),tuple(r.get('plan',[])))
                assert systems.setdefault((idx,tag),sig)==sig
            R.append(rows)
        pack=dict(**host,name=name,seed=a['seed'],rows=R)
        temp=f.with_suffix('.tmp')
        temp.write_bytes(gzip.compress(json.dumps(pack,separators=(',',':')).encode(),compresslevel=4));temp.replace(f)
        print(j,name,a['seed'],ans,flush=True)
if __name__=='__main__':
    if sys.argv[1]=='test':test(sys.argv[2],int(sys.argv[3]))
    elif sys.argv[1]=='generate':generate(sys.argv[2])
    else:execute(sys.argv[2])
