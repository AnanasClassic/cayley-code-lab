"""Independently audit the cyclic orbits against both published presentations.
The existence checks do not replace replay of the finite exclusion search.
"""
import json,csv,hashlib,zipfile,statistics as st,sys,subprocess
from pathlib import Path
from prepare import canonical,digest
def check(out,info,hs):
    z=info['z'];n=info['n']; seen=set();reps=[]; layers=[]; d=0
    for line in out.splitlines():
        p=line.split()
        if p[0]=='I':assert list(map(int,p[1:4]))==[n,z,n//z]
        if p[0]=='D':
            layers.append(list(map(int,p[1:-1]))+[float(p[-1])])
        if p[0]=='W':
            period=int(p[1]); x=tuple(int(j)-1 for j in p[2:]);assert tuple(sorted(set(x)))==x and min(x)>=0 and max(x)<n
            orb={tuple(sorted((i//z)*z+(i+t)%z for i in x)) for t in range(z)}
            assert len(orb)==period and min(orb)==x and seen.isdisjoint(orb)
            seen.update(orb);reps.append((period,x))
        if p[0]=='ALL':
            d,orbits,num=map(int,p[1:4]);t0,t1=map(float,p[4:])
    assert seen and d and len(reps)==orbits and len(seen)==num and all(len(w)==d for w in seen)
    assert [l[0] for l in layers]==list(range(2,d+1,2))
    assert all(l[7]==0 for l in layers[:-1]) and layers[-1][7]==orbits
    for rows in hs:
        for x in seen:
            w=sum(1<<j for j in x)
            if any((w&h).bit_count()%2 for h in rows):raise ValueError((info['name'],x))
    assert d<=info['prior'] and (not info['prior_exact'] or d==info['prior'])
    return seen,sorted(reps),d,layers,t0,t1
def run(label='cycles',replay=False):
    base=Path('results',label);qc=Path('qc')
    out=Path('tables');out.mkdir(exist_ok=True)
    records=[];times=[];spec=[];total=0
    archive=zipfile.ZipFile("source/benchmarks.zip");zfile=zipfile.ZipFile("source/matrices.zip")
    entries=json.loads((qc/'manifest.json').read_text())
    if label.startswith('kasai3'):
        entries=[v for v in json.loads((qc/'extra.json').read_text())if (base/(v['name']+'-012.json')).exists()]
    for a in entries:
        name=a['name'];raw=(qc/(name+'.txt')).read_bytes()
        assert digest(raw)==a['sha256']
        if name.startswith('K3'):
            from make_exact import lifted
            u=next(v for v in json.loads(Path("source/kasai.json").read_text())if v['n']==a['n'])
            eq=lifted(u['E'],u['P'])
            assert raw==eq
        else:
            eq=archive.read('H/'+name+'.txt')
            assert raw==zfile.read(name+'/H_sparse.txt')
            assert eq==zfile.read(name+'/H.txt')
        assert canonical(raw)==canonical(eq)==(a['n'],a['n']-a['k'],a['rref'])
        hs=[[int(r[::-1],2) for r in blob.splitlines()] for blob in (raw,eq)]
        for order in ['012','120','201']:
            result=json.loads((base/(name+'-'+order+'.json')).read_bytes())
            assert result['input']==a['sha256'] and result['name']==name and result['order']==order
            seen,reps,d,layers,t0,t1=check(result['output'],a,hs)
            if order=='012':
                old=seen
                records.append(dict(name=name,n=a['n'],k=a['k'],d=d,prior=a['prior'],prior_exact=a['prior_exact'],A=len(seen),orbits=len(reps),single=layers[-1][6],multi=len(reps)-layers[-1][6],wall_012=result['wall']))
                for nr,(period,x) in enumerate(reps,1):spec.append(dict(name=name,d=d,orbit=nr,period=period,support=' '.join(str(i+1) for i in x)))
                total+=len(seen)
            assert old==seen
            times.append(dict(name=name,order=order,n=a['n'],k=a['k'],d=d,orbits=len(reps),A=len(seen),single=layers[-1][6],multi=len(reps)-layers[-1][6],first=t0,wall=result['wall'],through_previous=sum(l[-1] for l in layers[:-1]),probes=sum(l[4] for l in layers)))
            if replay:
                fresh=subprocess.check_output([result['cmd'][0],str(qc/(name+'.txt')),order,'24'],text=True)
                again=check(fresh,a,hs)
                assert again[0]==seen
                assert [l[:-1] for l in again[3]]==[l[:-1] for l in layers]
        print(name,d,len(seen),len(reps),[r['multi'] for r in times[-3:]],round(records[-1]['wall_012'],3))
    for title,rows in [(label,records),(label+'-runs',times),(label+'-orbits',spec)]:
        with (out/(title+'.csv')).open('w',newline='') as f:
            w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
    print('MATCH',len(records),'codes',len(spec),'orbits',total,'original words',sum(r['wall_012'] for r in records),'seconds for 012')
if __name__=='__main__':run(next((s for s in sys.argv[1:]if not s.startswith('-')),'cycles'),replay='--replay' in sys.argv)
