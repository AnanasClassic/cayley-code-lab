from commonspec import *
import diverseplan
def arms():
    a=algorithms();b=diverseplan.arms()
    c=json.load(open('results/matlong/plan.json'))['methods']
    d={k:v for k,v in a.items()if k not in STIM}
    d.update({k:('geosearch',b[x])for k,x in [('prior','prior'),('regular','regular'),('whole32','whole'),('translate','translate'),('full','full')]})
    d['physical']=('geosearch',c['physical'])
    d.update({k:('modelwide',b[k])for k in ['tail','branch']})
    d.update({k:('historywide',k)for k in ['stern12','packed14','shift5-8','adaptive5-block','native-pair4','dumer4']})
    d['SA']=('wide','sa-0-14-4-50-0')
    d['degree']=['degree','sd-0-14-4-50-0','i-4-10-0-0','xa-50-45-0-128-1-12-2048-0']
    assert len(set(map(str,d.values())))==len(d)
    return d
if __name__=="__main__":
    H=inputs("common48");a=arms();print(list(a))
    schedule("common48",H,a,120,[81000187,81000188],2,276802)

