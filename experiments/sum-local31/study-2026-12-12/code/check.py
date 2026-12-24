"""Audit GF(2) witnesses and the small exact tests independently of search.cpp."""
from pathlib import Path
import json, subprocess, hashlib, os
from functools import lru_cache
import prepare
META={e['id']:e for e in json.loads(Path('manifest.json').read_text())}
@lru_cache(None)
def matrix(name):
    raw=Path('inputs',name+'.txt').read_bytes()
    if hashlib.sha256(raw).hexdigest()!=META[name]['sha256']:raise ValueError(name)
    return [int(line[::-1],2) for line in raw.splitlines()]
def verify(name,events):
    rows=matrix(name);m=META[name];n=m['n'];prev=n+1;last=0
    for t,w,s in events:
        assert 0<w==len(s)==len(set(s))<prev and min(s)>=1 and max(s)<=n and t>=last
        word=sum(1<<(i-1) for i in s)
        assert not any((r&word).bit_count()%2 for r in rows),(name,s)
        if m['target_kind']=='exact':assert w>=m['target']
        prev,last=w,t
def exact(name):
    a=matrix(name)[:];n=META[name]['n'];p=[];f=[]
    for j in range(n):
        k=len(p)
        w=next((i for i in range(k,len(a)) if a[i]>>j&1),None)
        if w is None:f.append(j);continue
        p.append(j);a[k],a[w]=a[w],a[k]
        for i in range(len(a)):
            if i!=k and a[i]>>j&1:a[i]^=a[k]
    assert len(f)<=20
    b=[(1<<j)+sum(1<<t for i,t in enumerate(p) if a[i]>>j&1) for j in f]
    x=0;best=n+1
    for i in range(1,1<<len(b)):
        x^=b[(i&-i).bit_length()-1];best=min(best,x.bit_count())
    return best
def parse(txt):
    ev=[]
    for line in txt.splitlines():
        p=line.split()
        if p and p[0]=='W':ev.append([float(p[1]),int(p[2]),list(map(int,p[3:]))])
    return ev
def audit_small():
    count=0
    for name,e in META.items():
        if e['stage']!='small':continue
        target=exact(name);weights=[]
        for m in ['chain-6','hash-6','sum-6','mlp-6','rand-6','perm-6','sum-6-15-3-3']:
            s=subprocess.check_output(['build/search','inputs/'+name+'.txt',m,'9983','1'],text=True,env={**os.environ,'VALIDATE':'1','ROUNDS':'1800'})
            events=parse(s);verify(name,events)
            assert events and events[-1][1]>=target
            count+=len(events);weights.append(events[-1][1])
        print(name,e['n'],e['k'],target,*weights,flush=True)
    print('Events',count)
if __name__=='__main__':audit_small()
