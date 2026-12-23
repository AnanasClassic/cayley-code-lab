from suiteplan import *
import subprocess,os,sys
def invoke(h,m,path="build/suite",seed=87871234,secs=4,steps=10,validate=True):
    env={**os.environ}
    if validate:env["VALIDATE"]="1"
    r=subprocess.run([path,str(h),m,str(seed),str(secs),'0',str(steps)],capture_output=True,env=env,text=True,timeout=secs+22)
    if r.returncode:raise RuntimeError((str(h),m,r.returncode,r.stderr,r.stdout[-500:]))
    w=[];metrics=[];counts=[];z=[]
    for q in r.stdout.splitlines():
        p=q.split()
        if p[0]=='W':
            v=int(p[2]);ids=tuple(map(int,p[3:]))
            if not z:
                rows=Path(h).read_text().split();n=len(rows[0]);z=[int(t[::-1],2)for t in rows]
            assert 0<v==len(ids)and len(set(ids))==v and 1<=min(ids)<=max(ids)<=n
            w0=sum(1<<(i-1)for i in ids)
            assert all((u&w0).bit_count()%2==0 for u in z)
            if w:assert v<w[-1][0]
            w.append((v,ids))
        if p[:2]==['F','route']:metrics.append(p[2:-1])
        if p[0]=='S':counts=list(map(int,p[1:-1]))
    assert w and counts,(h,m,r.stdout[-300:])
    return w,metrics,counts
def tests():
    n=0
    for label in ('pano','localhold','guardhold','protecthold','foldhold','tilehold'):
        a=json.load(open(label+'.json'))
        seen=set()
        for v in a:
            name=v['family'].split('-')[0]if label=='protecthold'else v['family']
            if name in seen:continue
            seen.add(name)
            h=Path('inputs',v['id']+'.txt')
            for m in (suite(),suite(95,24,12,70,J,R,'p'+K),suite(5,20,10,95,B,A,T)):
                w,M,c=invoke(h,m)
                if m==suite():print(v['id'],v['family'],w[-1][0],[(i[0][:7],i[9],i[12])for i in M],flush=True)
                n+=1
    print("verified",n)
if __name__=="__main__":tests()
