from pathlib import Path
src=Path('joinfair.cpp').read_text()
src=src.replace('#include "joinimpl.hpp"','#include "joinimpl.hpp"\n#include "sweep.hpp"')
src=src.replace('a.mode==6)for','a.mode%10==6)for')
src=src.replace('if(a.mode==1)v','if(a.mode>=20)Sweep<D>(v).template apply<true>(a.t,a.mode%10,a.p,a.B,a.l,a.b);\n            else if(a.mode>=10)Sweep<D>(v).template apply<false>(a.t,a.mode%10,a.p,a.B,a.l,a.b);\n            else if(a.mode==1)v')
Path('sweep.cpp').write_text(src)
s=Path('joinfair.py').read_text().replace('joinfair','sweeptest').replace('from joinpred','from sweepplan')
s=s.replace("if R['mode']in(1,2):","if R['mode']==21:assert ref<=R['matches']<=ref*t\n        elif R['mode']in(1,2):")
s=s.replace("if tag not in('anchor','rotHalf','rotAny'):","if not tag.startswith('roll') and tag!='anchor':")
s=s.replace('for t in range(3,min(9,m)):','for t in range(4,min(11,m)):')
s=s.replace('assert len(q)==7','assert len(q)==15')
s=s.replace('len(allgroups)*4*7*3*2','len(allgroups)*4*15*3*2')
s=s.replace('rng=random.Random(412411643);allgroups=[]','rng=random.Random(412411643);order_rng=random.Random(82167451);allgroups=[]')
s=s.replace('rng.shuffle(compilers)','order_rng.shuffle(compilers)').replace('rng.shuffle(order);schedule','order_rng.shuffle(order);schedule').replace('rng.shuffle(allgroups)','order_rng.shuffle(allgroups)')
# All windows must match the preceding benchmark, including its original interleaving of shuffles.
a=s.index('    meta=json.load(');b=s.index('    plan=dict(cases=cases')
s=s[:a]+'''    original=json.load(open("results/joinfair/plan.json"));cases=original["cases"]
    rng=random.Random(82167451);allgroups=[]
    for group in original["groups"]:
        views=group["views"]
        for win in views:
            rules=plans(len(win["U"]),win["t"])
            assert len(rules)==15
            for k in ("path","dp","faces","fixed"):assert list(rules[k])==win["rules"][k]
            win["rules"]=rules
        schedule=[]
        for attempt in range(3):
            compilers=['native','scalar'];rng.shuffle(compilers)
            for build in compilers:
                order=[[i,m]for i,w in enumerate(views)for m in w["rules"]]
                rng.shuffle(order);schedule.append([attempt,build,order])
        group["schedule"]=schedule
        allgroups.append(group)
    rng.shuffle(allgroups)
'''+s[b:]
Path("sweeptest.py").write_text(s)
s=Path("joinfair.sh").read_text().replace('joinfair','sweeptest').replace('sweeptest.cpp','sweep.cpp').replace('joinpred.py','sweepplan.py sweep.hpp')
Path("sweeptest.sh").write_text(s)
s=Path('joinstats.py').read_text().split('def summarize')[0].replace('joinfair','sweeptest').replace('len(trials)==28','len(trials)==60')
s=s.replace('logical=2*r[\'builds\']+r[\'probes\']','logical=(2 if r["mode"] <10 else 1)*r["builds"]+r["probes"]')
Path("sweepaudit.py").write_text(s)
