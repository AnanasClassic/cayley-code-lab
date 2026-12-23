"""Assert geometric, algebraic, and witness invariants at multiple restarts."""
from pathlib import Path
import math,collections,random,json,subprocess,sys,os,csv
def mode(i=55,a=92,j=2048,s=0,grid=2):
    from allocdevplan import mode as template
    return 'm'+template(i,a,j,grid)[1:]+f'.{s}'
def policy(block,base='part',cutoff=3,order=6,prefer=0):
    from diverseplan import arms
    return f"{arms()[base]}|{block}|{cutoff}|{order}|{prefer}"
def validate(file,rule,rounds=15,seed=82231,check=True,exe='build/matroid',seconds=40.):
    env=os.environ.copy()
    if check:env['VALIDATE']='1'
    cmd=[str(exe),str(file),rule,str(seed),str(seconds),'0',str(rounds)]
    res=subprocess.run(cmd,capture_output=True,text=True,env=env,timeout=seconds*1.5+30)
    assert res.returncode==0,(cmd,res.stderr,res.stdout[-500:])
    tags=collections.defaultdict(list);events=[];statistics=[]
    h=[int(s[::-1],2)for s in file.read_text().splitlines()];n=len(file.read_bytes().splitlines()[0])
    for line in res.stdout.splitlines():
        p=line.split()
        if not p:continue
        if p[0]=='W':
            t=float(p[1]);w=int(p[2]);S=list(map(int,p[3:]))
            assert 0<t<=seconds and 0<w==len(S)==len(set(S)) and 1<=min(S)<=max(S)<=n
            X=sum(1<<(i-1)for i in S)
            assert all((X&u).bit_count()%2==0 for u in h)
            assert not events or (events[-1][1]>w and events[-1][0]<=t)
            events.append((t,w,X))
        if p[0]=='F':tags[p[1]].append(p[2:])
        if p[0]=='S':statistics.append(p[1:])
    assert events and statistics,(file,rule)
    summary=statistics[-1]
    result=dict(n=n,bases=int(summary[0]),checks=int(summary[2]),probes=int(summary[5]),t=float(summary[-1]),w=events[-1][1],words=len(events))
    if tags['blocks']:
        u=tags['blocks'][0]
        names='M active distinct zero cover triangles pairs extra skip bad blocks'.split()
        result.update(zip(names,map(int,u[:-1])))
        assert result['M']<=result['distinct']<=n-result['zero']
    if tags['geo']:
        q=tags['geo'][0]
        M,active,blocks,nontrivial,bad,mixed,whole,marks,tries,moves=map(int,q[:10])
        k=M-active
        assert M==result['M'] and active==result['active'] and bad==result['bad'] and nontrivial==result['blocks']
        kinds=[tuple(map(int,v[:4]))for v in tags['inner']]
        assert sum(c*p for p,l,c,x in kinds)==M
        assert sum(c*l for p,l,c,x in kinds)==n-result['zero'] and sum(x for p,l,c,x in kinds)==k
        assert all(0<=x<=c*p for p,l,c,x in kinds)
        _,_,_,periods,repairs,paid,obligatory,_,interval=map(float,tags['laws'][0])
        assert (rounds>result['bases'] and result['w']==1) or result['bases']==rounds,(file,cmd,summary)
        assert periods==math.ceil(result['bases']/interval) and repairs<=periods and paid<=periods*k
        assert obligatory==periods*k and moves<=tries and len(kinds)>0
        result.update(selected=int(tags['opt'][0][1]),kinds=len(kinds),exact=tags['opt'][0][3],split=int(tags['opt'][0][2]),moves=moves,tries=tries)
        if float(tags['opt'][0][4])==0:assert abs(float(result['exact'])-result['selected'])<1.e-6
    result.update(strategy=tags['route'][0][0]if tags['route']else rule)
    return result,tags,[(w,u)for t,w,u in events]
def main(exe='build/matroid',tag='geoval'):
    rng=random.Random(13712943);out=[]
    for label in ('divfit','pointdev','costhold','allocdev'):
        H=json.load(open(label+'.json'))
        if label in ('allocdev','costhold'):H=H[::4]
        for j,r in enumerate(H):
            file=Path('inputs',r['id']+'.txt')
            scheme=rng.choice([20,22,32,35,39,44,48,50,51,52,53,54,55,56,57,58,59,64,69])
            intensity=rng.choice([0,5,12,23,55,92,145])
            if scheme%10==9 and j%2==0:intensity=0
            test=mode(scheme,intensity,rng.choice([3,5,9]),j%2,j%4)
            opts=[test]
            if label=='divfit':opts.append(policy(mode(55,92,4,1),order=6))
            for variant,setting in enumerate(opts):
                u,t,e=validate(file,setting,seed=500130+j,exe=exe)
                if label=='pointdev':
                    assert u['M']==r['params']['size'] and u['active']==u['M']-r['k']
                    assert sum(m for p,c,m in r['params']['kinds']if p>1)==u['blocks']
                if r['family']=='concatenated':
                    assert 7*u['M']==4*r['n'] and u['blocks']*7==r['n'] and u['triangles']==0
                out.append(dict(id=r['id'],family=r['family'],variant=variant,**u))
        print(label,len(out),'runs',sum(v['words']for v in out),'verified words',flush=True)
    with open('tables/'+tag+'.csv','w',newline='')as f:
        w=csv.DictWriter(f,fieldnames=sorted({k for x in out for k in x}));w.writeheader();w.writerows(out)
if __name__=='__main__':main(*sys.argv[1:])
