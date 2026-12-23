from horizons import reproduce
import json
from pointholdplan import arms as design
def arms():
    a=design()
    Q={key:a[key]for key in ('late','greedy','match-limit','same')}
    assert len(set(m.split('-',3)[3]for m in Q.values()))==1
    assert {m.split('-')[1]for m in Q.values()}=={'55','54','53','50'}
    return Q
def inputs():
    L=[x for x in json.load(open("pointlong.json"))if x['params']['range']==420]
    assert len(L)==48 and len({(x['family'],x['params']['rate'])for x in L})==48
    return [x['id']for x in L]
if __name__=="__main__":reproduce("pointclock","pointhold",arms(),3600.,275018531,inputs())
