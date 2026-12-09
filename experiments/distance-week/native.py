import os,sys,json,time,zipfile,subprocess,tempfile,signal,re
from pathlib import Path
root=Path(os.environ.get('DATA','.'))
cases=list(map(json.loads,(root/'results.jsonl').read_text().splitlines()))
source=zipfile.ZipFile(os.environ['MATRICES']) if 'MATRICES' in os.environ else None
def dual(rows,n):
    a=[int(s[::-1],2) for s in rows]
    piv=[]
    for j in range(n):
        k=len(piv)
        hit=next((i for i in range(k,len(a)) if a[i]>>j&1),None)
        if hit is None:continue
        a[k],a[hit]=a[hit],a[k]
        for i in range(len(a)):
            if i!=k and a[i]>>j&1:a[i]^=a[k]
        piv.append(j)
    return [''.join(str((v>>j)&1) for j in range(n)) for v in
            [(1<<f)|sum(((a[i]>>f)&1)<<p for i,p in enumerate(piv)) for f in range(n) if f not in piv]]
def run(method,c):
    name=c['id']
    path=Path('rows')/method/(name+'.json')
    if path.exists() and not (method=='BZ-vector' and name=='BZ_16' and json.loads(path.read_text())['limit']<1200) and not (method=='GUAVA' and name=='BZ_14' and json.loads(path.read_text())['limit']<600):return
    path.parent.mkdir(parents=True,exist_ok=True)
    h=(root/'H'/(name+'.txt')).read_text().splitlines()
    n=c['n']
    g=dual(h,n) if c['group']=='Legacy' else (source.read(name+'/G.txt').decode() if source else (root/'G'/(name+'.txt')).read_text()).splitlines()
    with tempfile.TemporaryDirectory() as t:
        p=Path(t)
        limit=5
        if method=='m4riCC':
            entries=[f'{i+1} {j+1} 1' for i,s in enumerate(h) for j,x in enumerate(s) if x=='1']
            (p/'h').write_text(f'%%MatrixMarket matrix coordinate integer general\n{len(h)} {n} {len(entries)}\n'+'\n'.join(entries)+'\n')
            args=[os.environ['M4RI'],'method=2','finH=h','wmax=0','start=-1','threads=1','debug=0','outC=words']
        elif method=='GUAVA-MW':
            (p/'g').write_text(f'{len(g)} {n} 2\n'+'\n'.join(' '.join(s) for s in g)+'\n')
            args=[os.environ['GUAVA_MW'],'g']
            limit=900 if name=='BZ_14' else 15 if name.startswith('BZ_') else 5
        elif method=='GUAVA':
            mat=str([list(map(int,s)) for s in g])
            (p/'job.g').write_text('LoadPackage("guava");; G:='+mat+'*One(GF(2));; C:=GeneratorMatCode(G,GF(2));; Print("DIST=",MinimumDistance(C),"\\n"); QUIT_GAP(0);')
            args=[os.environ['GAP'],'-q','-b','-T','-A','-x','4096','job.g']
            limit=600 if name=='BZ_14' else 30 if name.startswith('BZ_') else 5
        else:
            algo=5 if method=='BZ-vector' else int(method[-1])
            (p/'config.in').write_text(f'{algo}\n{5 if method.startswith("Table1") else 3}\n1\n10\n0\n')
            (p/'g').write_text(f'{len(g)} {n} matrix dimensions\n'+'\n'.join(' '.join(s) for s in g)+'\n')
            args=[os.environ['VECTOR' if method=='BZ-vector' else 'BZ'],'g']
            limit=1200 if method.startswith('Table1') else 1200 if method=='BZ-vector' and name=='BZ_16' else 600 if method=='BZ-vector' and name=='BZ_14' else 180 if name=='BZ_14' else 15 if name.startswith('BZ_') else 5
        start=time.monotonic()
        proc=subprocess.Popen(args,cwd=t,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,start_new_session=True)
        timed=False
        try:out=proc.communicate(timeout=limit)[0]
        except subprocess.TimeoutExpired:
            timed=True
            os.killpg(proc.pid,signal.SIGKILL)
            out=proc.communicate()[0]
        result=dict(id=name,method=method,seconds=time.monotonic()-start,limit=limit,status='timeout' if timed else 'error')
        text=out.decode(errors='replace')
        if not timed and proc.returncode==0:
            if method=='m4riCC':
                if (p/'words').exists():
                    w,*ix=min(list(map(int,s.split())) for s in (p/'words').read_text().splitlines() if s and not s.startswith('%'))
                    assert w==len(set(ix))==len(ix)>0 and min(ix)>0 and max(ix)<=n and all(sum(int(s[i-1]) for i in ix)%2==0 for s in h)
                    assert list(map(int,text.splitlines()[-1].split()[:2]))==[w,w]
                    result.update(weight=w,support=ix,status='completed')
            else:
                m=re.search(r'(?:DIST=|Minimum weight:\s*|Distance of input matrix:\s*)(\d+)',text)
                if m and int(m[1])>0:result.update(weight=int(m[1]),status='completed')
        if result['status']=='error':print(name,text[-450:],flush=True);return
        path.write_text(json.dumps(result))
        print(name,result,flush=True)
for method in sys.argv[1:]:
    for c in sorted(cases,key=lambda x:(x['group']!='Hernando',x['n'])):
        if os.getenv('ONLY') and c['id']!=os.environ['ONLY']:continue
        run(method,c)
