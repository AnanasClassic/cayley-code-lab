"""Cost of joins on projected binary codes. No distance or witness is supplied."""
import math,random,tempfile,sys,csv,subprocess
from pathlib import Path
from math import comb
from prepare import random_data
def family(m,t,c,full=False,limit=220e6):
    if m<100 and t<11:
        for r in ([65,80,100,125,160,225,400]if full else [100,160]):
            yield 5,r,0
    for mode in [3,4]:
        for p in (range(2,min(t,9))if full else [t//2+1]):
            q=t-p+1+int(mode==4)
            if q>=t or q>8 or p>8:continue
            for l in (sorted(set([m//2,round(m*.40),round(m*.6)]))if full else [m//2]):
                if max(comb(l,p),comb(m-l,q))>4800000:continue
                if comb(m-p,t-p)+comb(m-q,t-q)>limit:continue
                yield mode,p,l
    for p in (range(max(1,t-8),min(t,9)) if full else [t//2]):
        q=t-p
        if comb(m-q,p)<=4800000 and comb(m-p,q)<limit:
            yield 0,p,0
    a0=(t+1)//2
    for a in range(max(1,t-8,a0-1),min(t,9,a0+2)):
        b=t-a;l=(a*m-1)//t;r=m-l-1
        if min(a,b)<1 or l<a or r<b or m*comb(l-1,a-1)>limit:continue
        for B in ([1,2,4,8,12,16,24,32]if full else [8,16]):
            if B>l:continue
            base=comb(r+B-1,b)
            if base<=4800000 and (m+B-1)//B*base<limit:
                yield 1,a,B
    for p in set([t*(m//2)//m,(t*(m//2)+m-1)//m]):
        if 1<=p<=8 and 1<=t-p<=8 and comb(m//2,p)<=4.8e6 and comb((m+1)//2,t-p)*m<limit:
            yield 2,p,0
def bench(dest,exe='build/projtest',layout='quick'):
    if layout=='quick':
        cases=[(97,48,9,6),(108,54,13,7),(124,64,15,8),(131,57,15,8)]
    if layout=='model':
        cases=[(k+r,k,c,t)for k,r in [(36,48),(50,80),(61,62),(68,86),(87,75)]for c in [8,12,15,18,21]for t in range(3,10)if comb(k+c,t)/2**c<15e6]
    if layout=='large':
        cases=[(150,72,17,9),(155,80,19,10),(180,95,21,10)]
    cols='m c tail even t mode p B builds probes encounters matches tests peak hits bound elapsed reps'.split()
    with tempfile.TemporaryDirectory(dir='build')as tmp,open(dest,'w',newline='')as f:
        writer=csv.DictWriter(f,fieldnames=['n','k','excess']+cols);writer.writeheader()
        for n,k,c,t in cases:
            m=k+c;f0=Path(tmp)/'H.txt';f0.write_bytes(random_data(n,k,5713+n))
            cmds=[]
            for d,p,b in family(m,t,c,layout=='quick',10e6 if layout=='model'else 220e6):
                reps=max(1,min(4,int(2e4/(comb(m,t)/2**c+4000))))
                cmds.append(f'0 {m} {t} {d} {p} {b} 0 {reps}')
            if not cmds:continue
            random.Random(731+n+c+t).shuffle(cmds)
            s=subprocess.run([exe,str(f0),'728715'],input='\n'.join(cmds)+'\n',text=True,capture_output=True)
            assert not s.returncode,(n,k,c,t,s.stderr)
            rows=[]
            for line in s.stdout.splitlines():
                x=line.split();assert x[0]=='Y' and len(x)==len(cols)+1
                row={k:int(v)if k!='elapsed'else float(v)for k,v in zip(cols,x[1:])}
                row.update(n=n,k=k,excess=c);writer.writerow(row);f.flush()
                rows.append(row)
            assert len({x['bound']for x in rows})==1,(n,k,c,t)
            times=sorted(rows,key=lambda a:a['elapsed'])
            if layout!='model':
                for a in times[:2]+[a for a in times[2:]if a['mode']!=1]:
                    print(n,k,c,t,a['mode'],a['p'],a['B'],*(int(a[z]/a['reps'])for z in ('builds','probes','encounters','matches')),round(1e3*a['elapsed']/a['reps'],3),'ms',flush=True)
if __name__=='__main__':bench(*sys.argv[1:])
