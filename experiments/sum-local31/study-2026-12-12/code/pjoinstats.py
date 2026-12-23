from pjoinbase import *
from pjoinplan import design
def dev():
    l='pjoindev';p,H,M,S,rows=load(l);A=design()
    assert len(rows)==len(A)*180 and len(H)==90 and len(S)==2 and len(A)==93 and set(A.values())==set(M)
    T={};records=[]
    for r in rows:
        z,_=analyze_one(p,H,r)
        T[z['name'],z['seed'],z['method']]=z
        records.append(z)
    write(l+'-runs',records)
    cohorts={'all':list(H)}
    for g,b in [('thick',lambda v:v['parities']>=72),('thin',lambda v:0<v['parities']<72),('singular',lambda v:v['parities']==0),
                ('outer7',lambda v:v['location']==7),('outer12',lambda v:v['location']==12),('outer16',lambda v:v['location']==16)]:
        cohorts[g]=[h for h in H if b(T[h,S[0],A['inner']])]
    totals=[];winners={}
    for g,cases in cohorts.items():
        stats=[]
        for tag,m in A.items():
            R=[T[h,s,m]for h in cases for s in S]
            row=dict(group=g,tag=tag,H=len(cases),method=m,primary=mean(100*x['wall']/x['n']for x in R),pre=mean(100*x['prelim']/x['n']for x in R),
                hit=sum(x['wall']<=x['target']for x in R),base=sum(x['prelim']<=x['target']for x in R))
            row.update({s:mean(x[s]for x in R)for s in ('prelim','wall','s05','s01','setup','steps','full','completed','tests','trades','asked','passed','filled')})
            stats.append(row)
        stats.sort(key=lambda t:(t['primary'],t['s05'],t['tag']))
        W={}
        for prefix in ('c0','c1','g4','g5','g9','g13','g3','h',''):
            best=next(t for t in stats if t['tag'].startswith(prefix))
            W[prefix or 'best']=best['tag']
        print(g,len(cases),W,flush=True)
        for tag in dict.fromkeys([W['best'],W['c0'],W['c1'],W['g9'],'inner','main','raw']):
            x=next(t for t in stats if t['tag']==tag)
            print(tag,*(round(x[y],4)for y in ('primary','wall','prelim','hit','base','setup','steps','completed')),flush=True)
        totals.extend(stats);winners[g]=W
    write(l+'-totals',totals);Path('tables/pjoindev-winners.json').write_text(json.dumps(winners,indent=2)+'\n')
if __name__=="__main__":dev()
