"""Recheck geometry and affine cuts, then compare time and actual checks."""
from bandstats import *
import gateaudit,gatemac
def front(label,rows,pairs):
    eligible=collections.Counter()
    seen=collections.defaultdict(list)
    by={(r['name'],r['seed'],r['method']):r for r in rows}
    pairs=[p for p in pairs if set(p)<=set(x[2]for x in by)]
    for f in sorted(Path('results',label).glob('*.json.gz')):
        u=json.load(gzip.open(f));name,seed,_=u['group'];rr=u['records']
        for a,b in pairs:
            def trajectory(r):
                first=[];counts=[];tags=[];start=[]
                for w in r['windows']:
                    start.append((w['w'],w['sets']))
                    for i,x in enumerate(w['steps']):
                        j,t,mode,q,B,skip,build,look,comp,match,tests,peak,cert,lower,timer=x
                        first.append((j,t,skip,build,look,peak))
                        counts.append(tests)
                        tags.append(w.get('pins',{}).get(str(i),[0])[0])
                return first,counts,tags,start
            P=by[name,seed,a];Q=by[name,seed,b]
            X=rr[a];Y=rr[b]
            if 'windows'not in X or 'windows'not in Y:continue
            u0,c,r,g=trajectory(X);v0,d,s,h=trajectory(Y)
            yes=bool(u0==v0 and g==h and P['solved']and Q['solved']and X['seq']==Y['seq'])
            if yes and (a.endswith("Full")or a.endswith("Gate"))and a[:-4]==b[:-4]:
                assert all(i<=j for i,j in zip(c,d)),(name,a,b,c,d)
            seen[a,b].append(dict(name=name,seed=seed,method=a,control=b,complete=int(bool(P['solved']and Q['solved'])),same=int(yes),
                 initial=int(g[:1]==h[:1]),warm=int(X['after_probe']==Y['after_probe']),pins=sum(r),many=int(any(i>1 for i in r)),
                 selected=int(bool(sum(r))),checks=sum(c),ref=sum(d),
                 touched=sum(u for i,u in zip(r,c)if i)if yes else 0,touched0=sum(u for i,u in zip(r,d)if i)if yes else 0,
                 records=sum(y[3]+y[4]for y in u0),n=P['n'],family=P['family']))
    data=[];sums=[]
    for (a,b),rows in seen.items():
        d=dict(method=a,control=b,runs=len(rows))
        for k in ('initial','warm','complete','same','selected','many','pins','checks','ref','touched','touched0'):
            d[k]=sum(z[k] for z in rows)
        for k in ('checks','ref','selected','records'):
            d[k+'_same']=sum(z[k]for z in rows if z['same'])
        print('same work',a,b,d['same'],d['selected_same'],d['checks_same'],d['ref_same'],d['touched'],d['touched0'])
        data+=rows;sums.append(d)
    if data:write(label+'-table-pairs',data);write(label+'-work',sums)
def analyze(label="gatedev"):
    rows=verify(label,gateaudit,gatemac)
    pairs=[('overFull','overPrefix'),('overGate','overPrefix'),('overFull','overGate'),('overHist','overlap'),('overPrefix','prefixFree'),
           ('overFull','pair'),('prefixFull','prefixFree'),('prefixGate','prefixFree'),('prefixFull','prefixGate'),('pairGate','pair'),('pairFull','pair'),('pairFull','pairGate'),
           ('overHist','pair'),('overPrefix','pair'),('overFull','prefixFree'),('prefixFree','pair'),('overFull','overHist'),
           ('overFull','prefixFull'),('overFull','overlap')]
    contrast(label,rows,pairs);front(label,rows,pairs)
if __name__=='__main__':analyze(*sys.argv[1:])
