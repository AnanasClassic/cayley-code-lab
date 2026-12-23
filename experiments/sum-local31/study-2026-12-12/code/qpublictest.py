from qecaudit import *
def scheck():
    for j,x in enumerate(entries):
        r,p,h=inputs(x['id'])
        print(j,r['id'],end=' ',flush=True)
        a,c,w=qm.side(p,93516,trials=240)
        b,d,y=qm.side(p,93516,trials=240,raw=True)
        assert a[-1][1]==b[-1][1]and c['trials']==d['trials'],(a[-1],b[-1])
        for _,w,s in a+b:witness(r,h,s,w)
        print('ok',len(a),flush=True)
def ncheck():
    import subprocess
    from time import monotonic
    A=json.load(open("results/matlong/plan.json"))['methods']
    calls=[('geosearch',A['part']),('geosearch',A['local']),('wide','sd-0-14-4-50-0'),('modelwide','mlp-0-15-4'),('modelwide','sum-0-15-4')]
    for j,x in enumerate(entries):
        r,p,h=inputs(x['id'])
        print(j,r['id'],end=' ',flush=True)
        for k,(b,m) in enumerate(calls):
            cmd=['build/'+b,str(p),m,'93516','.10']
            try:res=subprocess.run(cmd,capture_output=True,timeout=2,text=True)
            except subprocess.TimeoutExpired:print('timeout',k,end=' ');continue
            if res.returncode:
                print('error',k,res.stderr[:90],end=' ');continue
            ok=0
            for line in res.stdout.splitlines():
                if line.startswith("W "):
                    _,t,w,*pos=line.split()
                    witness(r,h,list(map(int,pos)),int(w));ok+=1
            if not ok:print('no events',k,end=' ')
        print('end',flush=True)
if __name__=='__main__':(scheck if sys.argv[1]=='s'else ncheck)()
