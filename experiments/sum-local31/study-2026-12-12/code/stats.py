from check import *
import statistics as st
def data(label,partial=False):
    base=Path('results',label)
    plan=json.loads((base/'plan.json').read_bytes())
    allrows=[]
    stream=base/'events.jsonl.gz'
    if stream.is_file():
        import gzip
        with gzip.open(stream,'rb')as raw:
            for h,i,methods in plan['groups']:
                for m in methods:
                    r=json.loads(next(raw))
                    assert (r['name'],r['seed'],r['method'])==(h,i,m)
                    verify(h,r['events']);allrows.append(r)
            assert next(raw,None) is None
        return plan,allrows
    for h,i,methods in plan['groups']:
        for m in methods:
            p=base/f'{h}_{i}_{m}.json'
            if partial and not p.exists():continue
            r=json.loads(p.read_bytes())
            assert (r['name'],r['seed'],r['method'])==(h,i,m)
            verify(h,r['events']);allrows.append(r)
    return plan,allrows
def weight(r,t):
    return min([w for u,w,_ in r['events'] if u<=t]+[META[r['name']]['n']+1])
def summary(label,partial=False):
    plan,d=data(label,partial)
    t=plan['seconds']
    print(label,len(d),len(set((r['name'],r['seed'])for r in d)),{r['slurm'] for r in d},len(set((r['host'],tuple(r['cpu'])) for r in d)))
    rows=[]
    for m in sorted(set(r['method'] for r in d)):
        a=[r for r in d if r['method']==m]
        w=[round(st.mean(weight(r,x)for r in a),4)for x in [t/8,t/2,t]]
        n=[round(st.median(r['counts'].get(k,0)/r['wall'] for r in a))for k in ['bases','checks','queries']]
        extra=''
        if 'learn' in a[0]['counts']:
            learn=[r['counts']['learn'] for r in a if 'learn' in r['counts']]
            extra='L=%.3f ms recall=%.4f cap=%.4f'%(st.mean((x[1]+x[2])*1e3 for x in learn),st.mean(x[5]/x[3] for x in learn),st.mean(x[4]/x[3] for x in learn))
        rows.append((w[-1],m,len(a),w,n,extra))
    for _,m,num,w,n,ext in sorted(rows):print('%-19s %3d'% (m,num),w,n,ext)
if __name__=='__main__':
    import sys
    for name in sys.argv[1:]:summary(name,True)
