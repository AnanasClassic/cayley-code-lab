from pointstats import *
from pointdevplan import arms,RULES
def dev():
    p,H,M,S,rows=load("pointdev");assert len(H)==144 and len(rows)==32256 and len(S)==2
    assert p["seconds"]==.70
    a=arms();assert set(M)==set(a.values())
    stats=[proof(p,H,v)for v in rows];write("pointdev-runs",stats)
    out=[];rank={};groups=collections.defaultdict(list)
    for key,m in a.items():
        w=[v for v in stats if v['method']==m]
        rate=mean(v['wall']*100/v['n']for v in w)
        tag=key.split('-')[0]
        u=dict(tag=key,rule=tag,method=m,primary=rate,wt=mean(v['wall']for v in w),early=mean(v['early']*100/v['n']for v in w),
                probes=mean(v['speed']/1e6 for v in w),bases=mean(v['bases_s']for v in w),calls=mean(v['calls']/1e6 for v in w),
                mixed=mean(v.get('mixed',0.)for v in w),whole=mean(v.get('whole',0.)for v in w))
        out.append(u);groups[tag].append(u)
    out.sort(key=lambda r:(r['primary'],r['early'],r['tag']));write('pointdev-ranking',out)
    for x in out:
        key=x['rule']
        if key in rank:continue
        assert len(groups[key])==8
        rank[key]=x['tag']
        print(x['tag'],*(round(v,5)for v in list(x.values())[3:]),'grid',round(mean(v["primary"]for v in groups[key]),5))
    assert set(rank)==set(RULES)
    f=Path("tables/pointdev-winners.json");body=json.dumps(rank,indent=2)+'\n'
    if f.exists():assert f.read_text()==body
    else:f.write_text(body)
if __name__=="__main__":dev()
