from pathlib import Path
import gzip,json,collections
for label,methods in [('rankhold',('jointFree','overlap','pair')),('cyclehold',('cycHist','prefixFree','pair')),('twinhold',('pair',))]:
    hist={m:collections.Counter()for m in methods};extra=collections.defaultdict(collections.Counter)
    for f in Path("results",label).glob("*.json.gz"):
        rec=json.load(gzip.open(f));cost=0
        for m in methods:
            if m not in rec["records"]:continue
            v=rec['records'][m];p=hist[m];l=1+int(v['even']);start=v['probe_time']
            if 'P'in v['seq']:continue
            for w in v['windows']:
                z=1 if w['special']<4 else w.get('orbit',w.get('ballot'))[0]
                prev=0
                for j,t,mode,q,B,skip,build,look,comp,match,tests,peak,cert,lower,timer in w['steps']:
                    q,s,ev,u=w['sets'][j];r=len(u)-s-ev;W=w['w']
                    good=t>=4 and s==v['k'] and not v['even'] and r<22
                    ok=good and l==W
                    d=w['b']*W-prev*z
                    for typ,c in [('all',True),('even',v['even']),('cheap',good),('eligible',ok),('zero',ok and d==0),('near',ok and d<4),('fullzero',d==0),('qb',s==v['k'] and l==W)]:
                        if c:p[typ]+=tests
                    extra[m]['-'.join(map(str,(w['special'],v['even'],d if d<5 else 5,s!=v['k'],l==W)))]+=tests
                    l=lower;prev=cert
    for m in methods:
        p=hist[m];print(label,m,'all',p['all'],[(i,round(v/p['all'],3))for i,v in p.items()]);print(extra[m].most_common(7))
