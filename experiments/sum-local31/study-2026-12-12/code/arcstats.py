from bandstats import *
import arcaudit,arcverify,gatemac
from gateholdstats import holm
def diagnostic(label,rows,methods):
    by={(r["name"],r["seed"],r["method"]):r for r in rows}
    pairs=[];wins=[]
    for f in sorted(Path('results',label).glob('*.json.gz')):
        u=json.load(gzip.open(f));name,seed,_=u['group'];rr=u['records']
        def capture(tag):
            r=rr[tag];work=0;patterns=records=layers=origins=changed=0
            coords=[];schedules=[];prices=[];traces=[]
            for e in r.get("extra_paths",[]):
                if len(e)==5:prices.append(e)
            for i,w in enumerate(r.get("windows",[])):
                coords.append((w["w"],w["special"],[v[3]for v in w["sets"]]))
                schedules.append((w['w'],[y[0]for y in w['sets']]))
                traces.append([(v[0],v[1])for v in w['steps']])
                if w["special"]!=6:continue
                a,rule,v,pi=arcverify.shape(w);origins+=a
                changed+=sum(s!=rule for _,s in v)
                for z,step in enumerate(w["steps"]):
                    if step[5]:continue
                    layers+=1;work+=step[10];patterns+=w['band'][str(z)][2]
                    records+=step[6]+step[7]
            q=by[name,seed,tag]
            x=dict(name=name,n=q["n"],k=q["k"],family=q["family"],seed=seed,method=tag,arc=int(bool(origins)),
                   finished=q["solved"],time=q["time"],wall=q["wall"],kernel=q["kernel"],layers=layers,origins=origins,memory_fallback=changed,
                   checks=work,patterns=patterns,records=records,ratio=next((x[1]/x[2]for x in prices if x[2]>0 and x[1]<1e25),None),
                   old=prices[0][2] if prices else None,model=prices[0][1] if prices else None)
            wins.append(x)
            return x,coords,schedules,traces
        values={a:capture(a)for a in rr}
        for a,b in methods:
            if a not in values or b not in values:continue
            u,c,d,z=values[a];v,e,g,y=values[b]
            same=(c==e and u["arc"] and v["arc"])
            complete=bool(u["finished"]and v["finished"])
            equal=(same and d==g and z==y)
            if equal and complete and (b.endswith("Plain")or b.endswith("Loose")):assert u['checks']<=v['checks']
            pairs.append(dict(method=a,other=b,name=name,seed=seed,family=u["family"],used=u["arc"],other_used=v["arc"],same=int(bool(same)),
                  same_layers=int(bool(equal)),complete=int(complete),checks=u["checks"],other_checks=v["checks"],patterns=u["patterns"],
                  other_patterns=v["patterns"],records=u["records"],other_records=v["records"],time=u["time"],other_time=v["time"]))
    write(label+"-arcs",wins);write(label+"-work",pairs)
    for a,b in methods:
        v=[x for x in pairs if x["method"]==a and x["other"]==b]
        if not v:continue
        q=[x for x in v if x["same"]and x["complete"]]
        z=[x for x in q if x["same_layers"]]
        def sums(rows):return [sum(int(u[t])for u in rows)for t in ('checks','other_checks','records','other_records')]
        print('paired',a,b,len(v),sum(x["used"]for x in v),sum(x["same"]for x in v),len(q),*sums(q),'equal layers',len(z),*sums(z))
    return wins
def dev():
    label='arcdev'
    r=verify(label,arcaudit,gatemac)
    pairs=[(s,'overFull')for s in ('arc','arcMix','arcTry','arcHalf','arcBoost','arcShort','arcWide','arcFixed','pair')]
    pairs+=[('arc',s)for s in ('arcPlain','arcLoose','arcShort','arcWide','arcFixed')]+[('arcMix','arcTry')]
    contrast(label,r,pairs);z=diagnostic(label,r,pairs)
    for t in sorted(set(x["method"]for x in z)):
        s=[x for x in z if x["method"]==t]
        print(t,'#arc',sum(x['arc']for x in s),'memory',sum(x['memory_fallback']for x in s),'wall',round(st.mean(x['time']for x in s),5),'proven',sum(x['finished']for x in s))
if __name__=="__main__":dev()
