"""Independent cardinality of all matching supports, via the dual weight spectrum."""
from pathlib import Path
import math,collections,subprocess,sys,json,gzip,hashlib,time
from coveraudit import gen
from gateverify import pins
def orthogonal(v):
    piv={};d=[]
    for i,x in enumerate(v):
        u=1<<i
        while x:
            t=x.bit_length()-1
            if t not in piv:
                piv[t]=(x,u);break
            y,z=piv[t];x^=y;u^=z
        else:d.append(u)
    return d
def kraw(m,d,spectrum,max_j):
    assert spectrum[0]==1 and sum(spectrum.values())in(0,1<<d) and sum(map(abs,spectrum.values()))<=1<<d
    sums=[0]*(max_j+1)
    for x,c in spectrum.items():
        assert 0<=x<=m and c!=0
        a,b=0,1
        for t in range(max_j+1):
            sums[t]+=b*c
            z=(m-2*x)*b-(m+1-t)*a
            assert not z%(t+1)
            a,b=b,z//(t+1)
    ans=[x>>d for x in sums]
    assert all(x>=0 and x<<d==sums[i]for i,x in enumerate(ans))
    return ans
def enumerator(app,cols,step,extra,target):
    m=len(cols);rows=orthogonal(tuple(cols)+tuple(extra));d=len(rows)
    text=f'{m} {d}'
    mask=(1<<m)-1
    for y in rows:
        bit=((y>>m)&target).bit_count()%2
        text+=' '+str(bit)+' '+' '.join(format(((y&mask)>>j)&((1<<64)-1),'x')for j in range(0,m,64))
    app.stdin.write(text+'\n');app.stdin.flush()
    values=list(map(int,app.stdout.readline().split()))
    assert len(values)%2==0
    return d,kraw(m,d,dict(zip(values[::2],values[1::2])),step)
def replay(label,exe='build/signed_hist'):
    start=time.monotonic();root=Path('results',label)
    plan=json.loads((root/'plan.json').read_bytes())
    meta={x['id']:x for x in plan['cases']}
    index=collections.defaultdict(list)
    for j,key in enumerate(plan['groups']):index[key[0]].append(j)
    assert set(meta)==set(index)
    total=unique=steps=skips=spectrum_work=0
    methods=collections.Counter();plans=collections.Counter();memo={}
    with subprocess.Popen([exe],stdin=subprocess.PIPE,stdout=subprocess.PIPE,text=True,bufsize=1)as app:
        for name,ids in sorted(index.items()):
            raw=Path('inputs',name+'.txt').read_bytes()
            assert hashlib.sha256(raw).hexdigest()==meta[name]['sha']
            n,h,g,v=gen(raw)
            for i in ids:
                rec=json.loads(gzip.decompress((root/f'{i:05d}.json.gz').read_bytes()))
                assert rec['group']==plan['groups'][i]
                for method,r in rec['records'].items():
                    if 'windows'not in r:continue
                    from quotient import project
                    for win,V,K in project(v,len(g),r,method):
                        sets=win['sets'];plans[win['special']]+=1;local={}
                        for idx,(j,t,mode,p,B,skipped,build,look,comp,match,tests,peak,cert,lower,timer) in enumerate(win["steps"]):
                            if skipped:skips+=1;continue
                            R,target=pins(win,idx,V)
                            ptr=(j,tuple(R),target)
                            if ptr not in local:
                                q,s,ev,u=sets[j];m=len(u)
                                key=(tuple(sorted(V[x-1]for x in u)),tuple(R),target)
                                if key not in memo:
                                    c,S=enumerator(app,key[0],min(16,m),R,target);unique+=1
                                    assert c==m-s+len(R) and int(all(not x for x in S[1::2]))>=ev
                                    spectrum_work+=1<<c;memo[key]=S
                                local[ptr]=(m,memo[key]);total+=1
                            m,S=local[ptr]
                            steps+=1;methods[mode]+=1
                            if mode==10:
                                assert match<=S[t]
                            elif mode in (0,3,4,5,9):
                                assert match==S[t],(name,method,j,t,mode,match,S[t])
                            else:
                                assert mode in(1,2) and S[t]<=match<=S[t]*(t if mode==1 else m)
                            assert tests==match*(1<<(K-sets[j][1]))
            memo.clear()
        app.stdin.close()
        assert app.wait()==0
    out=dict(label=label,views=total,distinct_views=unique,dual_words=spectrum_work,verified=steps,skipped=skips,
             exact_counts=methods[0]+methods[3]+methods[4]+methods[5]+methods[9],multiplicity_bounds=methods[1]+methods[2],subset_bounds=methods[10],modes=methods,plans=plans,seconds=time.monotonic()-start)
    Path('tables',label+'-mac.json').write_text(json.dumps(out,indent=2)+'\n');print(out,flush=True)
if __name__=='__main__':
    for label in sys.argv[1:]:replay(label)
