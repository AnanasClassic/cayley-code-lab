from protectplan import policy,Path,json
import panorun as p
import subprocess
def run():
    H=p.inputs('localhold')
    method=policy()
    starts=json.load(open('results/localhold/plan.json'))['groups']
    cnt=a=b=0
    for name,i,_ in starts:
        info=p.l.META[name]
        if info['family']!='pinned':continue
        output=subprocess.check_output(['build/protect','inputs/'+name+'.txt',method,str(i),'60','0','32'],text=True)
        ev=p.l.parse(output);p.l.verify(name,ev)
        rows=[s.split()for s in output.splitlines()]
        v=next(t[2:]for t in rows if t[:2]==['F','zone'])
        w=next(t[2:]for t in rows if t[:2]==['F','outer'])
        x=info['params']['inserted']
        print(name,i,x,*v[:10],*w,flush=True)
        cnt+=1;a+=int(v[8])<=x;b+=int(w[5])<=x
    print(cnt,a,b,flush=True)
if __name__=="__main__":run()
