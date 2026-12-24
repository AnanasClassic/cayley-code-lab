from xmake import replace as sub
from pathlib import Path
src=Path('affinesearch.py').read_text()
src='''"""Column order reference methods for orders.pdf, Python 3.10+.

Input is the binary check matrix. Each round tests all the rows in a
systematic generator. The same solve() and scan are used in each mode.
Reported positions are one-based. These methods give upper bounds.
"""
'''+src[src.index('from pathlib'):]
src=sub(src,'def actions(kind,linear):','''def actions(kind,linear):
    if linear=="zero":
        return [[(basis,0)for _,basis in x]for x in flats(kind)]''')
src=sub(src,"mode='support'","mode='order'")
src=sub(src,"if rounds>1 and mode in ('physical','linear'):scheduler=Universal(blocks,k,mode=='linear')",
'''if mode=='order' and rounds>1:scheduler=Universal(blocks,k,"zero")''')
src=sub(src,"if mode not in ('support','physical','linear','shuffle')","if mode not in ('support','order','whole','shuffle','distinct')")
src=sub(src,"        elif i==0 or scheduler is None:plan=dp.plan(rng)",'''        elif mode=='whole':
            plan=[]
            for kind,rep in rng.sample(blocks,len(blocks)):
                plan.extend((v,0)for v in rep)
            plan=plan[:k]
        elif mode=='distinct':
            plan=[(c,0)for c in rng.sample(list(dict.fromkeys(c for c in C if c)),k)]
        elif i==0 or scheduler is None:plan=dp.plan(rng)''')
src=sub(src,"        if pred:\n            labelled+=1\n            words.append(pred)",
'''        if pred:raise AssertionError("all requested bits must be zero")''')
src=sub(src,"labelled=0;","")
src=sub(src,"words,pred,missing=solve(plan,C,g,rng)","words,pred,missing=solve(plan,list(dict.fromkeys(c for c in C if c)) if mode=='distinct' else C,g,rng)")
src=sub(src,'scheduler.schedules,labelled=labelled','scheduler.schedules')
src=sub(src,"choices=('support','physical','linear','shuffle'),default='support'",
'''choices=('support','order','whole','shuffle','distinct'),default='order' ''')
Path('ordsearch.py').write_text(src)
