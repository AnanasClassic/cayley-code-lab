"""Driver for bounded-weight spaces. Python 3.10+ and a C++17 spectra executable.
The elapsed time includes input, all pilots, checks on the witnesses and stopping.
The command-line 'minimum' lower bound is probabilistic unless marked exact.
"""
import argparse,json,os,subprocess,time
from pathlib import Path
from fractions import Fraction
from assure import Evidence,SCALE,chance
def clock():return time.clock_gettime(time.CLOCK_MONOTONIC)
def need(x,*msg):
    if not x:raise ValueError(msg or ('inconsistent output',))
def insert(L,x):
    while x:
        i=x.bit_length()-1
        if not L[i]:L[i]=x;return True
        x^=L[i]
    return False
def member(L,x):
    while x:
        i=x.bit_length()-1
        if not L[i]:return False
        x^=L[i]
    return True
def read(path):
    data=Path(path).read_bytes().split()
    if not data or not(1<=len(data[0])<=1024):raise ValueError("matrix size")
    n=len(data[0]);basis=[0]*n
    for s in data:
        if len(s)!=n or s.strip(b'01'):raise ValueError("binary rows required")
        insert(basis,int(s[::-1],2))
    return n,basis
def support(x):return [i+1 for i in range(x.bit_length())if x>>i&1]
class Verify:
    """Independent echelon update pivoted at the most significant bit."""
    def __init__(self,n,H,space,D):
        self.n=n;self.H=H;self.space=space;self.D=D
        self.L=[None]*n;self.S=0;self.size=0;self.order=0;self.best=n+1;self.witness=0
    def add(self,x):
        self.order+=1;weight=x.bit_count()
        need(0<x<1<<self.n and weight<=self.D,'weight')
        need(member(self.H,x)if self.space=='row'else not any((x&y).bit_count()%2 for y in self.H),'space')
        if weight<self.best:self.best=weight;self.witness=x
        v=(weight,self.order,x,x)
        while v[2]:
            i=v[2].bit_length()-1
            u=self.L[i]
            if u is None:
                self.S+=v[0];self.size+=1;self.L[i]=v;break
            if u>v:
                self.S+=v[0]-u[0];v,u=u,v;self.L[i]=u
            v=(v[0],v[1],v[2]^u[2],v[3])
    def state(self):return self.size,self.S,self.best
    def basis(self):return [u[3] for u in sorted(x for x in self.L if x)]
def argsplan(s,r,n):
    if isinstance(s,str):
        order,shift=map(int,s.split(':'));return min(n,max(0,r+shift)),order
    return s
def driver(path,*,space='row',D=12,goal='span',alpha=Fraction(1,1000000),stake=Fraction(99,100),
           pilot=0,style=3,seed='device',seconds=4.,limit=5000,method='4:22',visits=2000000,
           exe='build/spectra',batch=1,full=False,show=False,plan=None,extra=False,pack='plain',skip=0,fixed=False):
    begin=clock()
    need(limit>=0 and seconds>0 and batch>0 and visits>0)
    n,H=read(path);r=sum(bool(x)for x in H);r=n-r if space=='kernel' else r
    need(r>0,'empty nonzero space')
    m,a=argsplan(method,r,n)
    env={**os.environ,'DO_ALL':'1'}
    env.pop('SHOW_MASKS',None);env.pop('MASK_CELLS',None)
    env.pop('SKIP_SPAN',None);zlog=[]
    if skip:
        need(skip in (1,2) and goal=='span','span-only skipping')
        env['SKIP_SPAN']=str(skip)
    cells=None;breadth=1;msg='';ok_pack=True;aborted=0;law=chance
    if pack!='plain':
        from coverpairs import choose,from_cells
        need(plan is None,'complementary masks have a fixed size')
        env['MASK_CELLS']='1'
        cells=choose(n,D,m,a,pack)
        breadth=len(cells).bit_length()-1
        msg=' '+' '.join(str(u)for u in (breadth,*cells))
        law=lambda n,d,m,a:from_cells(n,d,m,a,cells)
    if show:env['SHOW_MASKS']='1'
    cmd=[str(exe),str(path),space,str(D),str(seed),str(pilot),str(seconds),str(begin),str(style)]
    audit=Verify(n,H,space,D)
    log=[];rec=[];masks=[];pe=None;serial=0;data=0;g=None
    with subprocess.Popen(cmd,env=env,stdin=subprocess.PIPE,stdout=subprocess.PIPE,text=True,bufsize=1)as proc:
        def pull():
            nonlocal data
            line=proc.stdout.readline()
            if not line:raise ValueError((cmd,'missing output',proc.poll()))
            data+=len(line);return line.split()
        try:
            need(pull()==['M',str(n),str(r),str(D),space,str(pilot),str(style)])
            while True:
                z=pull();c=z[0];v=z[1:]
                if c=='R':
                    t,w,*ids=map(int,v)
                    need(t==serial+(g is not None) and w==len(ids) and 1<=ids[0]<=ids[-1]<=n and ids==sorted(set(ids)))
                    x=sum(1<<(j-1)for j in ids);audit.add(x);rec.append([t,hex(x)])
                    continue
                if c=='F':
                    t,*ids=map(int,v)
                    need(show and t==serial+1 and len(ids)==len(set(ids))==m and all(1<=j<=n for j in ids))
                    masks.append(ids)
                    continue
                if c=='P':
                    need(g is None and pe is None);pe=list(map(int,v));continue
                if c=='Z':
                    info=list(map(int,v));need(info[0]==serial+1 and len(info)==6)
                    zlog.append(info);continue
                if c=='I':
                    init=list(map(int,v[:-1]))
                    need(g is None and tuple(init)==audit.state())
                    g=Evidence(n,r,D,*init[:2],mode=goal,alpha=alpha,stake=stake,coverage=law).initial(init[2])
                    iwall=clock()-begin
                elif c=='B':
                    serial+=1
                    b=list(map(int,v[:-1]))
                    j,M,A,k,h,z0,joined,pruned,examined,hits,queries,ok,u,s,w=b
                    need(j==serial and (m,a)==(M,A) and k+h==r and k+z0==m)
                    need(0<=hits<=examined<=visits and 0<=pruned<=joined and ok in (0,1))
                    need((u,s,w)==audit.state(),'wrong state',serial,(u,s,w),audit.state())
                    ok_pack &= bool(ok);aborted+=1-ok
                    if not serial%breadth:
                        g.update(m,a,ok_pack,u,s,w)
                        ok_pack=True
                    log.append(b+[float(v[-1]),clock()-begin])
                    continue
                elif c=='G':
                    need(int(v[0])==serial)
                    if serial<asked:break # the worker stopped on its deadline
                elif c=='E':
                    need(int(v[0])==serial and tuple(map(int,v[1:-1]))==audit.state())
                    break
                else:raise ValueError(z)
                if ((g.basic if fixed else g.first) is not None and not full)or serial+breadth>limit or clock()-begin>=seconds:break
                if plan:m,a=plan(serial,g)
                cnt=min(batch,(limit-serial)//breadth)*breadth;asked=serial+cnt
                proc.stdin.write(f"{cnt} {m} {a} {visits}{msg}\n");proc.stdin.flush()
            proc.stdin.close()
            # If we stopped after a full batch the worker prints an E marker.
            # Waiting for process termination also charges teardown to the run.
            for line in proc.stdout:
                z=line.split()
                need(z[0]=='E'and int(z[1])==serial and tuple(map(int,z[2:-1]))==audit.state())
            need(proc.wait()==0)
        finally:
            if proc.poll() is None:proc.kill();proc.wait()
    checks=audit.basis();L=[0]*n
    if skip:need(len(zlog)==serial,'use separate for span skipping')
    need(len(checks)==audit.size and all(insert(L,q) for q in checks) and sum(x.bit_count()for x in checks)==audit.S)
    res=dict(n=n,r=r,D=D,space=space,seed=str(seed),source=('system'if str(seed)=='device'else 'seeded'),
          alpha=str(alpha),stake=str(stake),pilot=pilot,style=style,method=method,visits=visits,limit=limit,
          seconds=seconds,init=init,pilot_work=pe,init_wall=iwall,final=list(audit.state()),
          pack=pack,cells=cells,breadth=breadth,projections=serial,unfinished=aborted,
          best=(audit.best if audit.witness else None),columns_1based=support(audit.witness),
          basis=[hex(q)for q in checks],**g.report())
    res.update(skip=skip,fixed=fixed)
    if extra:res.update(changes=rec,log=log,masks=masks,labels=zlog)
    res['wall']=clock()-begin
    return res
def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('path')
    p.add_argument('--exe',default='build/spectra')
    p.add_argument('--space',default='row',choices=['row','kernel'])
    p.add_argument('--goal',default='span',choices=['span','profile','minimum'])
    p.add_argument('--method',default='4:22',help='order:added positions, e.g. 3:15')
    p.add_argument('--pack',default='plain',choices=['plain','one','two','three','best3','pick'])
    p.add_argument('--skip',type=int,default=0,choices=[0,1,2],help='span only, requires separate binary')
    p.add_argument('--fixed',action='store_true',help='continue until the dimension bound is met')
    p.add_argument('--alpha',type=Fraction,default=Fraction(1,1000000))
    p.add_argument('--stake',type=Fraction,default=Fraction(99,100))
    p.add_argument('--D',type=int,required=True,help='weight cutoff')
    p.add_argument('--seconds',type=float,default=4.)
    p.add_argument('--seed',default='device')
    p.add_argument('--pilot',type=int,default=0)
    p.add_argument('--style',type=int,default=3)
    p.add_argument('--limit',type=int,default=5000)
    p.add_argument('--visits',type=int,default=2000000)
    p.add_argument('--output',type=Path)
    p.add_argument('--log',action='store_true')
    ns=vars(p.parse_args());save=ns.pop('output');log=ns.pop('log')
    obj=driver(**ns,extra=log,show=log)
    obj['interpretation']='Risk needs fresh conditionally uniform masks. A seeded run is a reproducibility experiment. A probabilistic lower endpoint does not prove optimality.'
    if save:save.write_text(json.dumps(obj,indent=2)+'\n')
    else:print(json.dumps(obj,indent=2))
if __name__=='__main__':main()
