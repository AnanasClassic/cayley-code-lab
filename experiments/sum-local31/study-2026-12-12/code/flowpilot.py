from pathlib import Path
import subprocess,os,json,time,random,sys,statistics as st,collections
def test(exe,d,loops,order,mode,formula,cap,depth,shard,total,lo=0,hi=1):
    env=dict(os.environ,R1=str(d),R2=str(loops),R3=str(order),R4=str(mode),R5=str(formula))
    cmd=[str(x) for x in ('build/'+exe,'qc/K48.txt',4,cap,31,lo,hi,depth,shard,total)]
    t=time.monotonic()
    out=subprocess.check_output(cmd,env=env,text=True,timeout=240)
    used=time.monotonic()-t
    p=out.splitlines()[-1].split()
    assert p[0]=='EXCLUDED'
    t0=out.splitlines()[-3].split()
    turn=sum(int(x.split(':')[1])for x in t0[1:]) if t0[0]=='T' else 0
    return dict(config=[d,loops,order,mode,formula],cmd=cmd,nodes=int(p[-2]),time=float(p[-1]),turn=turn,wall=used)
def explore(fname,exe='flow',variant=0):
    base=[(5,r,k,mode,0)for r in (3,7,16) for k in (0,1)for mode in (0,1,2,3,4,5,6,7)]
    if variant==1:base=[(d,r,k,u,p)for d in (4,)for r in (5,10,20)for k in (0,1)for u in (1,4,6)for p in (64,96,128,160,192)]
    if variant==2:base=[(d,r,k,u,p)for d in (4,5)for r in (4,8,16,32)for k in (0,1)for u in (1,4,6)for p in (128,)]
    cases=[(conf,shard)for shard in (11,42,18)for conf in base]
    random.Random(9354).shuffle(cases)
    f=open('logs/'+fname+'.lab','w')
    for i,(conf,shard)in enumerate(cases):
        w=test(exe,*conf,24,4,shard,73)
        f.write(json.dumps(w)+'\n');f.flush()
    f.close()
def summar(fname):
    d=collections.defaultdict(list)
    for line in open('logs/'+fname+'.lab'):
        a=json.loads(line);d[tuple(a['config'])].append(a)
    out=[]
    for c,arr in d.items():
        met=[st.mean(a[x]for a in arr)for x in ('time','nodes','turn')]
        out.append((len(arr),c,met))
    print(len(out),'configs')
    for n,c,v in sorted(out,key=lambda a:(-a[0],a[2][0]))[:6]:print(c,n,round(v[0],5),int(v[1]),int(v[2]))
if __name__=="__main__":
    if len(sys.argv)>2:explore(sys.argv[1],sys.argv[2],int(sys.argv[3]))
    summar(sys.argv[1])
