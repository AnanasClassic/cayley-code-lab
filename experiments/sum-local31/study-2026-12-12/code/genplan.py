from pathlib import Path
import json
from launch import make
def inputs():
    read=lambda p:json.loads(Path(p+'.json').read_text())
    base=[dict(a,J=0,L=0,z=0) for a in read('manifest') if a['stage']=='val' or a['stage']=='structured' and int(a['id'][-2:]) in (0,2,4,5)]
    sparse=read('spdev')+[a for j,a in enumerate(read('mixdev')) if j%8 in (2,4,5,7)]
    data=base+sparse
    Path('gdev.json').write_text(json.dumps(data,indent=2))
    return [a['id'] for a in data]
def G(m=1,g=3,t=14,s=4,b=50,f=1,r=100,x=50,d=0):
    return '-'.join(map(str,('g',m,g,t,s,b,f,r,x,d)))
def methods():
    return list(dict.fromkeys(['sd-0-14-4-50-0',G(0),G(),G(0,b=0),G(b=0)]+
        [G(g=j,t=t)for j in (3,4,5)for t in range(10,17)]+
        [G(g=4,t=12,r=r)for r in(50,70,140,200)]+[G(t=13,x=x)for x in(40,45,55,60)]+
        [G(t=13,s=s) for s in(1,2,6,9)]+[G(t=13,b=b) for b in (25,35,65)]+
        [G(t=13,f=f)for f in(0,3,17)]+[G(t=13,b=0,g=0)]))
if __name__=='__main__':
    make('gdev',inputs(),range(45127871,45127873),methods(),1.3,45311571)

