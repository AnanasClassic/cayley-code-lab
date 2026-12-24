from blockcheck import *
import os,time,socket,gzip,sys
def plan(label):
    rng=random.Random(63184155)
    data=json.load(open(label+'.json'))
    groups=[]
    for a in data:
        n=a['n'];m=a['k']
        # All choices in a block use the same stride, seed and block order.
        units=[x for x in range(1,m)if math.gcd(x,m)==1]
        for j,s in enumerate([1,m-1,units[(len(units)+1)//3]]):
            methods=[('anchored',1,0,3,1),('anchorTie',1,1,3,1),('stair',2,0,3,1),('stairTie',2,1,3,1),('proof',2,1,3,0)]
            if label=='cisgrid':
                methods+=[('scalar',2,1,3,1),('scalarNoTie',2,0,3,1),('proofNoTie',2,0,3,0),('proofAnchor',1,1,3,0)]
            if label=='kumar':
                if n<=152:methods+=[('plain',0,0,3,1)]
                methods+=[('pairs',2,1,2,1),('scalar',2,1,3,1)]
                if n<=159:methods+=[('scalarAnchor',1,0,3,1)]
            rng.shuffle(methods)
            groups.append([a['id'],j,901205+j,s,int(j==1),methods])
    rng.shuffle(groups)
    if label=='kumar':
        # Ensure each of the long runs for 174 has its own independent CPU.
        groups.sort(key=lambda t:(-int(t[0][-3:]),t[1]))
    out=Path('results',label);out.mkdir(exist_ok=True,parents=True)
    p=out/'plan.json';r=json.dumps(dict(items=data,groups=groups,cap=180 if label=='kumar'else 6),indent=2)+'\n'
    if p.exists():assert p.read_text()==r
    p.write_text(r)
    print(label,len(groups),sum(len(g[-1])for g in groups),digest(p.read_bytes()))
def run(label):
    out=Path('results',label);p=json.load(open(out/'plan.json'))
    rank=int(os.environ.get("SLURM_PROCID",0));nt=int(os.environ.get("SLURM_NTASKS",1))
    cpus=sorted(os.sched_getaffinity(0));assert len(cpus)==1
    bd=Path(os.environ['BINDIR']);meta={a['id']:a for a in p['items']}
    info=dict(slurm=os.environ.get('SLURM_JOB_ID'),cpu=cpus,rank=rank,host=socket.gethostname(),
              binaries={z.name:digest(z.read_bytes())for z in bd.iterdir() if z.is_file()})
    cap=p['cap']
    for i in range(rank,len(p['groups']),nt):
        group=p['groups'][i];h,j,seed,stride,rev,ms=group
        a=meta[h];f=Path("inputs",h+'.txt');dst=out/f"{i:05d}.json.gz"
        if dst.exists():
            assert json.load(gzip.open(dst))['group']==group;continue
        row=[]
        for tag,how,b,last,c in ms:
            assert digest(f.read_bytes())==a['sha']
            binary=bd/('simple'if tag.startswith('scalar')else 'wave')
            start=time.monotonic()
            u=subprocess.run([str(binary),str(f),*map(str,(how,b,last,c,stride,rev,seed,cap,start))],capture_output=True,timeout=cap+20,text=True)
            wall=time.monotonic()-start
            if u.returncode:raise RuntimeError((tag,u.stderr))
            s=u.stdout.splitlines()[-1].split()
            assert s[0]=='R'
            row.append(dict(tag=tag,settings=[how,b,last,c,stride,rev],wall=wall,log=u.stdout))
            print(i,h,tag,round(wall,4),*s[1:7],*s[9:11],flush=True)
        data=dict(group=group,rows=row,**info)
        q=dst.with_suffix('.tmp');q.write_bytes(gzip.compress(json.dumps(data).encode()));q.replace(dst)
if __name__=="__main__":
    if sys.argv[1]=='plan':plan(sys.argv[2])
    else:run(sys.argv[1])
