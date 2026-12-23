"""Cross-checks before timed runs."""
import os, subprocess
from check import *
def invoke(name,app,m,seed=217861,bases=600):
    env={**os.environ,'ROUNDS':str(bases),'VALIDATE':'1'}
    buf=subprocess.check_output(['build/'+app,'inputs/'+name+'.txt',m,str(seed),'60'],text=True,env=env)
    ev=parse(buf);verify(name,ev)
    counts=next(x for x in buf.splitlines() if x.startswith('S ')).split()
    assert ev and (int(counts[1])==bases or ev[-1][1]==1)
    return [z[1:] for z in ev],counts[1:-1]
def main():
    total=0
    for name,e in META.items():
        if e['stage']!='small':continue
        d=exact(name);w=[]
        for m in ['sa-0-15-4','sc-0-13-4-50-1','sd-0-14-4-50-1','st-9-15-4','sd-0-14-4-50-0']:
            ev,_=invoke(name,'sweep',m,bases=1200)
            assert ev[-1][0]>=d
            total+=len(ev);w.append(ev[-1][0])
        print(name,d,*w)
    print(total,'valid small records')
    for num in range(10):
        name='dev%03d'%num
        a,c=invoke(name,'search','sum-0-15-4',bases=50)
        b,d=invoke(name,'sweep','sa-0-15-4',bases=50)
        assert a==b and c[:5]==d[:5],(name,a[-1],b[-1],c,d)
        for tag in ['sc-0-13-4-50-1','sd-0-14-4-50-0','sd-0-14-4-45-1']:
            assert invoke(name,'sweep',tag,bases=75)==invoke(name,'scalar',tag,bases=75)
    print('10 identical one-slot prefixes and 30 identical SIMD vs scalar prefixes')
if __name__=='__main__':main()
