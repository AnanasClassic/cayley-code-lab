from protectstats import analyze_one,arms
import subprocess,json
import panorun as p
from pathlib import Path
H={v['id']:v for v in p.inputs('protecthold')}
D=arms();count=0
for j,name in enumerate(list(H)[1::42]):
    for key,m in D.items():
        trial=m.removeprefix('z-')
        cmd=['build/'+('e_scalar' if m.startswith('z-') else 'protect'),'inputs/'+name+'.txt',trial,'51573512','60','0','43']
        out=subprocess.check_output(cmd,text=True)
        s=p.l.parse(out);p.l.verify(name,s)
        z=dict(chosen=trial,record=[])
        for ln in out.splitlines():
            x=ln.split()
            if x[0]=='S':z.update(zip('bases swaps checks inserts queries quick seen count1 count2 count4'.split(),map(int,x[1:-1])))
            if x[0]in('T','F','M','U','L'):z['record'].append(x)
        row=dict(name=name,method=m,counts=z,events=s,seed=51573512,job=1,cpu=0,wall=60)
        try:q,tr=analyze_one(dict(seconds=60),H,row);count+=1
        except Exception:
            print(name,m,out[-1350:]);raise
print("OK",count)
