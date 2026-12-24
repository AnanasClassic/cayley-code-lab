import csv,subprocess
from panel import *
d=ROOT/'build/audit'
d.mkdir(exist_ok=True,parents=True)
src=(ROOT/'sum8192.cpp').read_text().split('int main(')[0]
point='inline int quad(int i,int j,int b,int c){'
assert src.count(point)==1
(d/'sum_core.hpp').write_text(src.replace(point,'vector<U> trace;\n    '+point+'''
        trace.push_back((U(i)<<39)|(U(j)<<26)|(U(max(b,c))<<13)|U(min(b,c)));'''))
subprocess.run(['c++','-O3','-std=c++17','-Ibuild/audit','replay.cpp','-o',d/'replay'],check=True)
rows=list(csv.DictReader(open('results/raw.csv')))
assert len(rows)==480
with open('results/replay.csv','w') as f:
    wr=csv.writer(f)
    wr.writerow('matrix seed rounds extra best quads extraquads postbest'.split())
    for row in rows[::4]:
        args=[row[x] for x in 'seed rounds extra best'.split()]
        ok,q,e,b=subprocess.check_output([d/'replay','H/'+row['matrix'],*args],text=True).splitlines()[-1].split()
        k=int(row['k'])
        assert ok=='OK' and int(q)==int(row['checks'])-k*(k+1)//2 and e==row['extracount'] and b==row['postbest']
        wr.writerow([row['matrix'],*args,q,e,b]);f.flush()
