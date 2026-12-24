"""Development only. Fixed table widths and attempted bases for all choices."""
from pathlib import Path
import math,collections,random,json,subprocess,sys,os,csv,time
from geoval import mode,policy,validate
def setup(key,repeat):
    common=lambda i,a=0,x=0:policy(mode(i,a,repeat,x),prefer=5)
    if key=='atoms':
        return 'build/atom',{f's{s}r{d}x{a}':policy(mode(59,0,repeat,s)+f'.{d}.{a}',prefer=5)
                  for s in (2,3)for d,a in ((0,0),(1,0),(2,0),(3,0),(4,0),(5,0),(2,1),(4,1))}
    if key=='symbols':
        return 'build/symbol',{
            'raw':common(50),'mean':common(54),'whole':common(52),'support':common(59,0,1),
            'align':common(59,0,2),'groups':common(59,0,3),'groupquota':common(55,92,3),
            'alignquota':common(55,92,2),'mean-sig':common(54,0,3),
            'unif-sig':common(52,0,3),'same-sig':common(50,0,3)}
    if key=='mechanism':
        return 'build/matroid',{
            'shuffle':common(50),'exchange':common(20),'ordinary':common(52),'dense':common(58),
            'proportion':common(57),'exact':common(53),'mean':common(54),'budget':common(55,92),
            'support':common(59),'thermal':common(59,25),'scale':common(59,80),
            'adaptive-sig':common(55,92,1),'support-sig':common(59,0,1)}
    raise KeyError(key)
def run(key='mechanism',bases=1024,interval=256,rep=1,label='matdev'):
    import matcases
    matrix=json.load(open(label+'.json'))
    binary,A=setup(key,interval)
    rng=random.Random(65213925)
    tasks=[(h,i)for h in matrix for i in range(rep)]
    rng.shuffle(tasks)
    out=Path('tables',f'{key}-{label}-{bases}-{interval}-{rep}.csv')
    start=time.monotonic();print(len(tasks),len(A),out,flush=True)
    data=[]
    if out.exists():data=list(csv.DictReader(out.open()))
    done={(q['id'],int(q['run']),q['tag'])for q in data}
    with out.open('a',newline='')as f:
        writer=None
        for num,(h,i)in enumerate(tasks):
            filename=Path('inputs',h['id']+'.txt')
            assert matcases.digest(filename.read_bytes())==h['sha256']
            order=rng.sample(list(A.items()),len(A))
            for tag,m in order:
                if (h['id'],i,tag)in done:continue
                seed=34712320+i
                a,t,e=validate(filename,m,bases,seed,False,binary,60.)
                assert a['bases']==bases and 'M'in a and 'kinds'in a
                record=dict(id=h['id'],family=h['family'],run=i,tag=tag,method=m,seed=seed,dim=h['params']['M'],**a)
                if writer==None:
                    writer=csv.DictWriter(f,fieldnames=record)
                    if not data:writer.writeheader()
                writer.writerow(record);f.flush();data.append(record)
            if (num+1)%10==0 or num+1==len(tasks):print(num+1,len(data),round(time.monotonic()-start,1),flush=True)
    assert len(data)==len(tasks)*len(A)
    return out
def report(file,print_families=True):
    rows=list(csv.DictReader(open(file)));keys=list(dict.fromkeys(r['tag']for r in rows))
    groups=collections.defaultdict(dict)
    for r in rows:groups[r['id'],int(r['run'])][r['tag']]=r
    H=[t for t in groups.values()if len(t)==len(keys)]
    print('H',len(H),'methods',len(keys),'max missing ranks',max(abs(int(z['M'])-int(z['dim']))for h in H for z in h.values()))
    for h in H:assert len({r['probes']for r in h.values()})==1
    from statistics import mean
    def score(A,j):return mean(100*int(t[j]['w'])/int(t[j]['n'])for t in A)
    order=sorted(keys,key=lambda j:score(H,j))
    print(*(f'{j} {score(H,j):.4f} / {mean(float(t[j]["t"])for t in H):.4f}'for j in order),sep='\n')
    if not print_families:return
    print(*order)
    for fam in sorted({h[keys[0]]['family']for h in H}):
        L=[h for h in H if h[keys[0]]['family']==fam]
        print(fam,*[round(score(L,j),2)for j in order])
if __name__=="__main__":
    if sys.argv[1:2]==['report']:report(sys.argv[2])
    else:report(run(*[x if j in (0,4)else int(x)for j,x in enumerate(sys.argv[1:])]))
