"""Synthetic calibration of the price of one exact join. No holdout codes."""
import random,math,sys,collections,os,subprocess
from math import comb
from pathlib import Path
from functools import lru_cache
def valid(m,p,q,l,r):
    assert q<=r<=m-p and p<=l<=m-q and l+r>=m-1
    return sum(comb(j-1,p-1)*comb(min(r,m-j),q)for j in range(p,l+1))
def rows():
    return [tuple(map(int,l.split()))for l in Path('results/joinprice/probes').read_text().splitlines()]
def project():
    rng=random.Random(27403065);f=Path('results/joinprice');f.mkdir(exist_ok=True,parents=True)
    bysize=collections.Counter();probes=[]
    for step in range(500000):
        t=rng.choice([4,5,6,6,7,7,8,8,9,10,11,12])
        m=rng.randint(32,121 if t<=9 else 70);p=t//2+rng.choice([-1,0,0,1,1,2]);q=t-p
        if not 1<=min(p,q)or max(p,q)>8:continue
        M=m-t;z=rng.choice([0,1,2,3,4,5])
        x=rng.randint(1,M+1);y=rng.randint(0,min(M,x))
        if z==1:y=0
        if z==2:x=M+1
        if z==3:y=x-1
        if z==4 and p==q:x=M+1;y=0
        l=x+p-1;r=m-p-y
        L=comb(l,p);R=comb(r,q);w=L+R
        if L>5000000 or w>10500000 or w<300 or min(L,R)<.001*w:continue
        s=min(23,w.bit_length())
        if bysize[s]>=(230 if s<21 else 105):continue
        c=max(5,min(22,L.bit_length()+rng.randint(-10,8)))
        if rng.random()<.30:c=rng.randint(9,22)
        V=valid(m,p,q,l,r)
        if V/(1<<c)>min(10500000,w*45):continue
        if m-c<14:continue
        if step>200000 and min([bysize[j]for j in range(9,24)])>=105:break
        d=rng.choice([1,1,2])
        bysize[s]+=1;probes.append([len(probes),m,c,p,q,l,r,d])
    text=''.join(' '.join(map(str,v))+'\n'for v in probes)
    path=f/'probes'
    if path.exists():assert path.read_text()==text
    path.write_text(text)
    print(bysize,len(probes),sum((comb(l,p)+comb(r,q)+valid(m,p,q,l,r)/2**c)*6 for i,m,c,p,q,l,r,d in probes))
def run():
    me=os.environ['SLURM_PROCID'];total=os.environ['SLURM_NTASKS']
    folder=Path('results/joinprice')
    with open(folder/'probes')as f,open(folder/(me+'.trace'),'w')as outfile:
        subprocess.run([os.environ['BINDIR']+'/price',me,total],stdin=f,stdout=outfile,check=True)
    print(me,'ok')
if __name__=='__main__':globals()[sys.argv[1]]()
