"""Instrument the linear method selected by GUAVA 3.23 on each code."""
from pathlib import Path
import tempfile,json,os,sys,selectors,subprocess,re,random,platform
from compareall import qp,now
from web171plan import freeze
from commonspec import inputs
from genmatrix import generator,check
P=Path
GAP=P(os.environ['CLASSICAL_GAP']).resolve()
SRC=GAP.parent/'pkg/guava-3.23/lib/codeops.gi'
SEED=81000188
def gapbody():
    lines=SRC.read_text().splitlines();i=498
    assert lines[i]=='function(C)'
    j=lines.index('end);',i)
    body='\n'.join(lines[i:j])
    point='          minwt := WeightVecFFE(AClosestVec);'
    assert body.count(point)==1
    save=r'''          Print("U ",i," ",minwt," ",Positions(AClosestVec,One(F)),"\n");'''
    # Some GAP representations lack Positions(v,1). A direct index filter
    # returns the support in the unchanged coordinate order.
    return body.replace(point,point+'\n'+save.replace("Positions(AClosestVec,One(F))","Filtered([1..n],t->not IsZero(AClosestVec[t]))"))
def calc(path,h,sec,raw=False):
    with tempfile.TemporaryDirectory()as d:
        env={**os.environ,"HOME":d}
        body=gapbody()
        t=now();a=path.read_bytes();g=generator(a,h)
        text='LoadPackage("guava");; G:='+str([list(map(int,s))for s in g])+'*One(GF(2));; C:=GeneratorMatCode(G,GF(2));; '
        text+=r'''fn:=ApplicableMethod(MinimumDistance,[C]);;
if StartlineFunc(fn)<>499 or PackageInfo("guava")[1].Version<>"3.23" then Error("unexpected GUAVA method"); fi;
'''
        text+=('RunWithLog:='+body+'end;;\n' if not raw else '')+'Print("DIST=",'+('MinimumDistance'if raw else 'RunWithLog')+'(C),"\\n"); QUIT_GAP(0);\n'
        p=P(d,'job.g');p.write_text(text)
        tm=now()-t
        proc=subprocess.Popen([str(GAP),'-q','-r','-b','-T','-A','-x','8192',str(p)],cwd=d,env=env,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,bufsize=0)
        sel=selectors.DefaultSelector();sel.register(proc.stdout,selectors.EVENT_READ)
        events=[];comb=[];data=b'';read=b'';done=None;proof=None;timeout=False
        while True:
            left=sec-(now()-t)
            if left<=0 or not sel.select(max(0,left)):
                timeout=True;proc.kill();break
            part=os.read(proc.stdout.fileno(),65536);stamp=now()-t
            if not part:break
            data+=part;read+=part
            while b'\n'in data:
                l,data=data.split(b'\n',1)
                if l.startswith(b'U '):
                    v=list(map(int,re.findall(rb'\d+',l)));j,w,*s=v
                    events.append([stamp,w,s]);comb.append(j)
                if l.startswith(b'DIST='):
                    done=int(l[5:]);proof=stamp
        sel.close();proc.wait();elapsed=now()-t
        if not timeout and(not done or proc.returncode):
            raise ValueError((h['id'],proc.returncode,read[-460:]))
        qp.verify(h,a,events,elapsed)
        check(a,h,g)
        if done and events:assert events[-1][1]==done
        if not done and not events:print('no output',h['id'],read[-275:],flush=True)
        return dict(method='GUAVA',wall=elapsed,proof_time=proof,term='proved'if done else 'limit',events=events,counts=dict(final=done,prep=tm,orders=comb))
def pair(h,name,sec):
    p=P('inputs',h['id']+'.txt')
    if name=='GUAVA':return calc(p,h,sec)
    assert name=='local'
    spec=json.load(open('results/common48/plan.json'))['methods']['local']
    e,c,t=qp.native(P("build"),p,spec,name,SEED,sec);qp.verify(h,p.read_bytes(),e,t)
    assert e
    return dict(method=name,wall=t,events=e,counts=c,term='search',proof_time=None)
def main(mode):
    H=inputs("common48");ref={h['id']:h for h in H}
    if mode=='qa':
        for name in ['CT_5','CT_6','CT_7','CT_12']:
            h=next(h for h in json.load(open("web171.json"))if h['id']==name);p=P("ghcheck/H",name+".txt")
            r=calc(p,h,10.);a=calc(p,h,10.,True)
            assert a['counts']['final']==r['counts']['final']==r['events'][-1][1],(r,a)
            print(name,r['counts']['final'])
        for i in ['common480000','common481602','common484601']:
            z=pair(ref[i],'GUAVA',3.3)
            print(i,z['term'],z['counts']['orders'],round(z['wall'],2))
        return
    g=random.Random(9385914);dest=P('results/gappair');allh=[]
    for f in sorted(set(h['family']for h in H)):
        q=[h for h in H if h['family']==f];g.shuffle(q);allh.append(q)
    groups=[[u['id'],g.sample(['GUAVA','local'],2)]for a in zip(*allh)for u in g.sample(a,len(a))]
    sha=freeze(dest/'plan.json',dict(groups=groups,seed=SEED,sec=120,methods=['GUAVA','local'],code=qp.digest(P(__file__).read_bytes()),binary=qp.digest(P("build/geosearch").read_bytes()),gap=qp.digest(GAP.read_bytes()),src=qp.digest(SRC.read_bytes())))
    print(sha,len(ref),sys.version.split()[0],platform.machine(),flush=True)
    for i,(ident,order) in enumerate(groups):
        q=dest/(ident+'.json')
        if q.exists():
            o=json.load(open(q));assert o['plan']==sha and [r['method']for r in o['rows']]==order;continue
        h=ref[ident];p=P('inputs',ident+'.txt')
        assert qp.digest(p.read_bytes())==h['sha256']
        rows=[]
        for m in order:
            p.read_bytes()
            r=pair(h,m,120.);rows.append(r)
            print(i,ident,m,r['term'],len(r['events']),round(r['wall'],3),flush=True)
        freeze(q,dict(id=ident,plan=sha,rows=rows))
if __name__=="__main__":main(sys.argv[1])
