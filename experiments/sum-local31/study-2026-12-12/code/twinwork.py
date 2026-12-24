"""Trace accounting. Runs exclude incomplete trajectories ONLY here.
The main comparisons retain every start, including both timeouts in a pair."""
import gzip,json,csv,math,sys,collections
from pathlib import Path
from panostats import write
def account(label):
    root=Path('results',label)
    plan=json.load(open(root/'plan.json'));sec=plan['seconds']
    cases={v["id"]:v for v in plan["cases"]}
    by=collections.defaultdict(collections.Counter);detail=[]
    for i,grp in enumerate(plan['groups']):
        rec=json.load(gzip.open(root/f"{i:05d}.json.gz"))
        name,seed,methods=grp
        fam=cases[name]['family'];meta=rec['records']
        for left,right in [('pair','pairThree'),('pair','pairDP'),('pair','pairOne'),('adapt','faces'),('overlap','overlapraw'),('cycleonly','cycleplain'),('overlapall','bandall')]:
            if left not in meta or right not in meta:continue
            u,v=meta[left],meta[right]
            exact=all(w['status']=='exact'and w['wall']<=sec for w in (u,v))
            def sequence(d):
                return [(w['sets'],w['b'],w['w'],[(s[0],s[1],s[5],s[12])for s in w['steps']])for w in d['windows']]
            same=u['after_probe']==v['after_probe'] and sequence(u)==sequence(v)
            m=collections.Counter()
            m.update(total=1,exact=int(exact),same=int(same),complete_identical=int(same and exact))
            if exact and same:
                D=[collections.Counter(),collections.Counter()]
                for j,d in enumerate((u,v)):
                    x=D[j]
                    x.update(time=d['wall'],kernel=d['kernel_time'],plan=d['plan_time'],warm=d['probe_time'])
                    for w in d['windows']:
                        for s in w['steps']:
                            if s[5]:continue
                            x.update(layers=1,terms=int(s[1]>=5),builds=s[6],queries=s[7],records=s[6]+s[7],tests=s[10],hits=s[9],visits=s[8])
                            if s[1]>=5:x.update(big=s[6]+s[7])
                        if 'image'in w:x.update(lift=w['image'][2])
                    for k,i0 in x.items():m[('l_'if j==0 else 'r_')+k]+=i0
                a,b=D
                if left in ('pair','adapt'):
                    for k in ('layers','tests','hits','terms','lift'):assert a[k]==b[k],(name,seed,k,a,b)
                m.update(active=bool(a['terms']),changed=bool(a['records']!=b['records']),smaller=int(a['records']<b['records']))
            for group in ('all',fam,'shifts' if fam in ('circulant','qc-dense','qc-sparse') else 'other'):by[left,right,group].update(m)
    for (x,y,g),d in by.items():
        keys=['total','exact','same','complete_identical','active','changed','smaller']
        fields=['layers','terms','time','kernel','plan','warm','queries','builds','records','tests','hits','visits','big','lift']
        d=dict(left=x,right=y,group=g,**{k:d[k]for k in keys+[a+k for k in fields for a in ('l_','r_')]})
        if g=='all':print(label,x,y,*[d[k]for k in keys],d['l_terms'],d['l_records'],d['r_records'],d['l_tests'],d['r_tests'],round(d['l_time'],3),round(d['r_time'],3))
        detail.append(d)
    write(label+'-traces',detail)
if __name__=='__main__':
    for x in sys.argv[1:]or ['twinhold','orbitrep']:account(x)
