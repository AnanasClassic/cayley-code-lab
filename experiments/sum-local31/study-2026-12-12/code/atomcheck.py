from geoval import *
from matcases import STANDARD
def audit(h,scheme,amount,sig,order,seed,base=13,exe='build/atom'):
    tests=[]
    for rule in (0,1,2,3,4,5):
        d=mode(scheme,amount,5,sig,order)+f'.{rule}.{int(rule in(2,5))}'
        data,t,events=validate(Path('inputs',h['id']+'.txt'),policy(d,prefer=5),base,seed,True,exe)
        if 'M'in h['params']:assert h['params']['M']==data['M'],(h['id'],h['params']['M'],data['M'])
        q,s,atoms,lost,num,counts,w,*freq=map(int,t['dirs'][0])
        assert q==rule and atoms==s*base*h['k'] and 0<=num<=counts<=5*num
        grades=sum(map(int,t['grade'][0][1:]))
        if rule:assert sum(freq)+lost==grades
        else:assert not any(freq) and not lost
        if rule in (1,2):assert not lost
        if rule==1:assert freq[0]==0 and sum(freq[4:])==0
        assert t['packed'][0][0]==str(sig)
        tests.append((data,t,events))
    assert tests[0][2]==tests[1][2],h['id']
    for name in ('packed','geo','laws','blocks'):
        end= -1 if name=='blocks'else None
        assert all(t[name][0][:end]==tests[0][1][name][0][:end]for _,t,_ in tests),name
    # Identity mapping is exactly reproducible, including all table hits.
    for attr in ('m','grade','nav'):
        assert tests[0][1][attr]==tests[1][1][attr],attr
    return sum(len(x[2])for x in tests)
def allcases(exe='build/atom',sample=1):
    cases=json.load(open('matdev.json'))[::int(sample)]
    tests=words=0
    for j,h in enumerate(cases):
        words+=audit(h,[50,52,54,55,59,59][j%6],0 if j%2 else 92,2+j%2,j%4,16205+j,13,exe)
        tests+=6
    print(len(cases),'matrices',tests,'runs',words,'words verified',flush=True)
if __name__=='__main__':allcases(*sys.argv[1:])
