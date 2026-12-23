"""Independent audit of timed d-2 exclusions, capping each observation at 90 s."""
from collections import defaultdict, Counter
import csv,json,statistics as st,sys,math
from pathlib import Path
from exact_run import digest
def dump(file, rows):
    with open('tables/'+file+'.csv','w',newline='')as f:
        writer=csv.DictWriter(f,fieldnames=rows[0]);writer.writeheader();writer.writerows(rows)
def analyze(label):
    metadata={r['name']:r for file in ('cycles','kasai3')for r in csv.DictReader(open('tables/'+file+'.csv'))}
    data=defaultdict(list);binaries=defaultdict(set);fixed=defaultdict(set)
    costs=[];miss=Counter()
    for path in sorted(Path('results',label).glob('*.json')):
        r=json.loads(path.read_bytes());m=r['method'];h=r['name'];c=r['cutoff'];T=r['cap']
        rep=r['rep'];q=r['output'];f=r['cmd'];ok=r['finished'];a=metadata[h]
        assert int(a['d'])==int(a['prior'])==c+2 and T==90
        if label=='zen':
            assert len(r['cpu'])==1 and r['job']=='189362'
            fixed[h].add((r['host'],tuple(r['cpu'])))
        binaries[f[0]].add(r['binary'])
        if m=='kasai':
            p=f[2];assert ['--threads','1'] in [f[i:i+2]for i in range(len(f))]
            assert int(f[f.index('--max-weight')+1])==c
            if ok:
                obj=json.loads(q);assert obj['complete'] and not obj['found'] and obj['max_weight']==c and obj['n']==int(a['n']) and obj['stabilizer_rows']==0
        elif m.startswith('qr'):
            p=f[2];obj=json.loads(q)
            assert f[5:7]==['--threads','1'] and f[7:11]==['--cutoff',str(c),'--protocol',m[2:]]
            assert obj['coverage_scope']=='full' and obj['status']=='excluded' and obj['k']==int(a['k']) and obj['sector']=='z'
            assert obj['last_excluded_cutoff']>=c
        elif m in ('branch','hybrid','shrink'):
            p=f[1];assert q.splitlines()[-1].split()[:2]==['EXCLUDED',str(c)]
        else:
            p=f[1];assert q.splitlines()[-1].split()[:2]==['LOWER',str(c+2)]
        assert digest(p)==r['input']
        t=r['wall'];assert t>0 and (t<=T if ok else t>=T*.995)
        if not ok:miss[m]+=1
        data[h,m].append((rep,min(T,t)))
        costs.append(dict(name=h,method=m,rep=rep,cutoff=c,cap=T,elapsed=t,capped=min(T,t),complete=ok))
    assert all(len(v)==1 for v in fixed.values())
    assert all(len(v)==1 for v in binaries.values())
    tasks=sorted(set(h for h,m in data));methods=sorted(set(m for h,m in data))
    assert len(tasks)==21
    med=[]
    for h in tasks:
        row={'name':h,'n':int(metadata[h]['n']),'cutoff':int(metadata[h]['d'])-2}
        for m in methods:
            a=sorted(data[h,m]);assert [i for i,t in a]==list(range(1 if label=='exclusion'else 3))
            row[m]=st.median(t for i,t in a)
        med.append(row)
    dump(label+'-times',costs);dump(label+'-median',med)
    g=st.geometric_mean
    summary=[]
    for block,selected in [('all',med),('Webster',[r for r in med if not r['name'].startswith('K')]),('Kasai',[r for r in med if r['name'].startswith('K')]),('d24',[r for r in med if r['cutoff']==22])]:
        for m in methods:
            vec=[r[m]for r in selected];names=[r['name']for r in selected]
            other='qrw30-auto' if 'qrw30-auto'in methods else 'kasai'
            ref=[r[other] for r in selected]
            stats=dict(group=block,method=m,n=len(vec),total=sum(vec),geomean=g(vec),slowest=max(vec),wins=sum(r[m]==min(r[t]for t in methods)for r in selected),
                 timeouts=sum((not item['complete']) and item['name']in names and item['method']==m for item in costs),reference=other,relative_speed=g(ref)/g(vec),
                 paired_wins=sum(a<b for a,b in zip(vec,ref)))
            summary.append(stats)
            if block in ['all','d24']:print(label,block,m,len(vec),*['%.4g'%stats[k]for k in ('total','geomean','wins','timeouts','relative_speed','paired_wins')])
    dump(label+'-total',summary)
if __name__=='__main__':
    for label in sys.argv[1:] or ['zen','mac2','mac','exclusion']:analyze(label)
