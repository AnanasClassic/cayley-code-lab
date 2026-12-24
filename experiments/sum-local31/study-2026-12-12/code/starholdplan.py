from tangentplan import tangent,trial,json,Path,make
from foldholdplan import close
def arms():
    a=json.load(open("tables/harrisdev-winners.json"))["all"]
    b=json.load(open("tables/tangentdev-winners.json"))["all"]
    f=json.load(open("tables/folddev-winners.json"))["all"]
    z=dict(star=a["c70"],off=trial(0,68,4,256,135),quarter=a["c35"],full=a["c100"],
        zero=a["c0"],log=a["log"],corr=a["corr"],plane=tangent(1),tangent=tangent(2),
        equal=b["q0"].replace("_70_0-","_70-"),cheap=b["q1"],linear=b["q2"],winner=b["planes"],
        previous=f["best"],untied=f["fixed"],direct=f["direct"],imp='i-4-10-0-0')
    assert z["star"]==trial(70,68,4,256,135)
    for k in ("star","off","corr","log","zero","plane","tangent","full","winner"):
        z["top-"+k]=close(z[k],mode="top")
    for k in ("star","off","winner"):z["scalar-"+k]="z-"+z[k]
    return z
def freeze():
    names=[v['id']for v in json.load(open("starhold.json"))]
    M=list(dict.fromkeys(arms().values()));print(len(M),'methods',arms())
    make('starhold',names,[46836528,46836529,46836530],M,3,308534508,rounds=1024)
if __name__=="__main__":freeze()
