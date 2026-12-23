#!/usr/bin/env python3
"""Find a light nonzero binary kernel word. Diagnostics and output are JSON.
The search never uses a catalogue answer. An exact label needs a lower bound.
"""
import argparse,json,sys,tempfile,time,random,subprocess,hashlib,math
from pathlib import Path
from itertools import combinations,permutations
from recognize import parse,serialize,rref,identify
ROOT=Path(__file__).resolve().parent
clock=time.monotonic
def wt(x):return x.bit_count()
def mask_to_indices(x):
    while x:
        v=x&-x;yield v.bit_length()
        x^=v
def from_indices(v,n):
    if not v or not all(type(i) is int and 1<=i<=n for i in v)or len(set(v))!=len(v):raise ValueError("invalid support")
    return sum(1<<(i-1)for i in v)
def check_word(x,rows,n):
    if x<=0 or x.bit_length()>n or any(wt(a&x)%2 for a in rows):raise ValueError("candidate failed original H")
def generators(n,b):
    piv=sum(row&-row for row in b)
    for j in mask_to_indices(((1<<n)-1)^piv):
        bit=1<<(j-1)
        yield bit,bit|sum((row&-row) for row in b if row&bit)
def minor_words(q):
    J,L,z,E=q['J'],q['L'],q['z'],q['E']
    for I in combinations(range(L),J+1):
        a=0
        for b in I:
            for p in permutations(i for i in I if i!=b):
                v=sum(E[j][i]for j,i in enumerate(p))%z
                a^=1<<(z*b+v)
        if a:yield a
def rotates(x,z):
    y=list(mask_to_indices(x))
    return {sum(1<<(((i-1)//z)*z+((i-1+t)%z)) for i in y)for t in range(z)}
def sparse(n,rows):
    if not rows or len(rows)>2048 or any(not 2<=wt(v)<=16 for v in rows):return False
    deg=[0]*n
    for v in rows:
        for i in mask_to_indices(v):deg[i-1]+=1
    return 2<=min(deg)==max(deg)<=6
class Trial:
    def __init__(self,src,seconds,seed,mode,all_min=False):
        self.start=clock();self.end=self.start+seconds;self.seed=seed;self.mode=mode;self.all_min=all_min
        self.n,self.h=parse(src);self.base=rref(self.h);self.r=len(self.base);self.k=self.n-self.r
        self.lb=1;self.best=self.n+1;self.word=0;self.events=[];self.log=[];self.shape=None
        self.am=None;self.orbits=[];self.reps=[];self.digest=hashlib.sha256(serialize(self.n,self.h).encode()).hexdigest()
    def record(self,x,source):
        w=wt(x)
        if x and w<self.best:
            check_word(x,self.h,self.n)
            if w<self.lb:raise RuntimeError("bounds conflict")
            self.best=w;self.word=x
            self.events.append(dict(method=source,weight=w,time=round(clock()-self.start,8)))
    def cheap(self):
        # Zero and repeated columns characterize weights one and two.
        seen={};cols=[0]*self.n
        for i,a in enumerate(self.h):
            for j in mask_to_indices(a):cols[j-1]|=1<<i
        equal=zeros=0
        for j,c in enumerate(cols):
            if not c:
                self.record(1<<j,"zero-column");zeros+=1
            if c in seen:
                other,hits=seen[c]
                if c:self.record((1<<j)|(1<<other),"equal-columns")
                equal+=hits;seen[c]=(other,hits+1)
            else:seen[c]=(j,1)
        if self.best>2:self.lb=3
        else:self.lb=self.best;self.am=zeros if self.best==1 else equal
        self.log.append(dict(test='weights-1-2',lower=self.lb))
        if self.lb==3 and self.mode=='prove' and self.n<=1500:
            pairs={};triples=quad=0
            for i,c in enumerate(cols):
                if i%16==0 and clock()>self.end:return
                for j in range(i):
                    e=c^cols[j]
                    if e in seen:
                        self.record((1<<i)|(1<<j)|(1<<seen[e][0]),"column-triple")
                        triples+=1
                    if e in pairs:
                        other,count=pairs[e]
                        self.record((1<<i)|(1<<j)|other,"column-quad")
                        quad+=count;pairs[e]=other,count+1
                    else:pairs[e]=((1<<i)|(1<<j),1)
            if self.best<5:
                self.lb=self.best;self.am=(triples if self.best==3 else quad)//3
            else:self.lb=5
            self.log.append(dict(test='weights-3-4',lower=self.lb))
    def brute(self,G):
        x=0;m=self.n+1;nm=0
        for j in range(1,1<<len(G)):
            x^=G[(j&-j).bit_length()-1][1]
            w=wt(x)
            if w<m:m=w;nm=0;self.record(x,'Gray')
            if w==m:nm+=1
            if not j%8192 and clock()>=self.end:return
        self.lb=m;self.am=nm
        self.log.append(dict(test='all-messages',nonzero=(1<<len(G))-1,lower=m))
    def generic(self,g,until):
        """Arbitrary-length fallback. A member always stays in original coordinates."""
        rnd=random.Random(self.seed);g=g[:]
        while clock()<until and self.best>self.lb:
            i=rnd.randrange(len(g));a,v=g[i];mask=v^a
            if not mask:break
            q=rnd.randrange(wt(mask));t=mask
            for _ in range(q):t&=t-1
            c=t&-t
            for j,(b,y) in enumerate(g):
                if i!=j and c&y:g[j]=(b,y^v)
            g[i]=(c,v)
            sample=rnd.sample(range(len(g)),min(96,len(g)))
            for l,j in enumerate(sample):
                y=g[j][1];self.record(y,'integer-walk')
                for t in sample[:l]:self.record(y^g[t][1],'integer-walk')
    def child(self,cmd,until):
        remaining=until-clock()
        if remaining<=.004:return None
        try:
            q=subprocess.run(cmd,capture_output=True,timeout=remaining,text=True)
            if q.returncode:raise RuntimeError(str(cmd[0])+": "+q.stderr[-500:])
            return q.stdout
        except subprocess.TimeoutExpired:
            self.log.append(dict(test=Path(cmd[0]).name,completed=False))
            return None
    def search(self,rows,g,until):
        if self.best<=self.lb or clock()>=until:return
        tilted=64<=self.r<=512 and self.n<=1024 and sparse(self.n,rows) and self.mode!='uniform'
        binary=ROOT/'build'/('tilted'if tilted else 'wide')
        if self.n>1024 or not binary.exists() or self.mode=='python':
            self.generic(g,until);return
        path=self.tmp/'search.txt';path.write_text(serialize(self.n,rows))
        if clock()+.01>=until:return
        mode='td-75-0-72-0-13-50-2048' if tilted else 'sd-0-14-4-50-0'
        mark=clock()
        output=self.child([str(binary),str(path),mode,str(self.seed),str(max(.001,until-mark-.003)),str(time.clock_gettime(time.CLOCK_MONOTONIC))],until+.05)
        if output:
            for line in output.splitlines():
                p=line.split()
                if p and p[0]=='W':
                    x=from_indices(list(map(int,p[3:])),self.n);check_word(x,self.h,self.n)
                    if wt(x)!=int(p[2]):raise ValueError("reported weight mismatch")
                    if wt(x)<self.best:
                        self.record(x,mode)
                        self.events[-1]['time']=round(mark-self.start+float(p[1]),8)
            self.log.append(dict(test=mode,completed=True))
    def prove(self,q,until):
        exe=ROOT/'build/allwords'
        if not exe.exists():return
        path=self.tmp/'proof.txt';path.write_text(serialize(self.n,q['rows']))
        cap=min(self.best if self.all_min else self.best-2,24 if q['J']==3 else 40)
        cap-=cap%2
        if cap<2:return
        candidates=list(range(self.lb + self.lb%2,cap+1,2))
        for c in candidates:
            if c<self.lb or (c>=self.best and not self.all_min):continue
            t=clock()
            output=self.child([str(exe),str(path),str(q['J']),str(c),'31'],until)
            if not output:break
            lines=output.splitlines();v=lines[-1].split()
            if v[:8]!=['COMPLETE',str(c),'0',str(q['L']),'31',str(min(7,c+1)),'0','1']:raise ValueError("partial coverage")
            minima=set()
            for l in lines:
                fields=l.split()
                if fields[0]!='W':continue
                x=from_indices(list(map(int,fields[2:])),self.n);check_word(x,self.h,self.n)
                if wt(x)!=int(fields[1]) or wt(x)>c:raise ValueError('bad weight in proof')
                if wt(x)<self.best:minima.clear()
                self.record(x,'parity-search')
                if wt(x)==self.best:minima.add(x)
            if minima:
                self.lb=self.best
                reps={}
                for x in minima:
                    orb=rotates(x,q['z'])
                    y=min(orb,key=lambda a:tuple(mask_to_indices(a)))
                    reps[y]=len(orb)
                self.am=sum(reps.values())
                self.orbits=[dict(support=list(mask_to_indices(x)),period=p)for x,p in reps.items()]
            else:self.lb=c+2
            if self.lb>self.best:raise RuntimeError("inconsistent proof")
            self.log.append(dict(test='parity-search',through=c,lower=self.lb,completed=True,nodes=int(v[-2]),elapsed=clock()-t))
            if self.lb==self.best and (not self.all_min or self.am is not None):break
    def solve(self):
        if not self.k:return self.result()
        self.cheap()
        g=list(generators(self.n,self.base));self.record(min((x for _,x in g),key=wt),'systematic')
        if self.k<=20 and (self.all_min or self.best!=self.lb):
            self.brute(g);return self.result()
        if self.lb==self.best and (not self.all_min or self.am is not None):return self.result()
        q=None
        if self.mode not in ['uniform','python','heuristic']:
            try:q=identify(self.n,self.h,self.base,until=min(self.end,clock()+max(.025,(self.end-clock())*.18)))
            except TimeoutError:self.log.append(dict(test="presentation",completed=False))
        with tempfile.TemporaryDirectory()as tmp:
            self.tmp=Path(tmp)
            if q:
                self.shape={k:q[k] for k in ('J','L','z','rank','order','E')}
                self.lb+=self.lb%2
                for x in minor_words(q):self.record(x,'cofactor')
                if q['J']==3:
                    self.prove(q,self.end if self.mode=='prove' else self.end-.1*max(0,self.end-clock()))
                    self.search(q['rows'],g,self.end)
                else:
                    t=clock()
                    split=t+(.12 if self.mode=='prove' else .75)*max(0,self.end-t)
                    self.search(q['rows'],g,split);self.prove(q,self.end)
            else:self.search(self.h,g,self.end)
        return self.result()
    def result(self):
        exact=self.lb==self.best and self.k>0
        ret=dict(n=self.n,k=self.k,rank=self.r,sha256=self.digest,status='zero-code' if not self.k else 'exact' if exact else 'bounds',elapsed=clock()-self.start,seed=self.seed,mode=self.mode)
        if self.k:
            check_word(self.word,self.h,self.n)
            ret.update(lower=self.lb,upper=self.best,support=list(mask_to_indices(self.word)),index_base=1,events=self.events,checks=self.log)
            if self.shape:ret['presentation']=self.shape
            if self.am is not None:ret['multiplicity']=self.am
            if self.orbits:ret['orbits']=self.orbits
        return ret
def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("H",type=Path);parser.add_argument("--seconds",type=float,default=5.)
    parser.add_argument("--seed",type=int,default=58130437);parser.add_argument("--output",type=Path)
    parser.add_argument("--mode",choices=['auto','prove','heuristic','uniform','python'],default='auto')
    parser.add_argument("--all",action='store_true',help="attempt a full multiplicity calculation, if supported")
    parser.add_argument("--verify",type=Path,help="independently verify one witness in an output JSON")
    a=parser.parse_args()
    if a.seconds<=0 or not math.isfinite(a.seconds)or not 0<=a.seed<2**64:parser.error('expected a positive time and a uint64 seed')
    src=a.H.read_text()
    if a.verify:
        v=json.loads(a.verify.read_text())
        n,h=parse(src)
        if v['sha256']!=hashlib.sha256(serialize(n,h).encode()).hexdigest():raise ValueError('input digest mismatch')
        x=from_indices(v['support'],n);check_word(x,h,n)
        if wt(x)!=v["upper"]:raise ValueError('weight mismatch')
        obj=dict(verified=True,weight=wt(x),claim="nonzero word only")
    else:obj=Trial(src,a.seconds,a.seed,a.mode,a.all).solve()
    s=json.dumps(obj,indent=2)+'\n'
    if a.output:
        if a.output.resolve()==a.H.resolve():parser.error('output must differ from H')
        a.output.write_text(s)
    else:sys.stdout.write(s)
if __name__=="__main__":main()
