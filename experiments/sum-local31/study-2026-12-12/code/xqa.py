"""Use previous cases with proved d as external checks that projection modes are active."""
import subprocess,collections,os,csv
from xmake import OPTIONS
from exaudit import gen,parse,validate_case
from pathlib import Path
def qa():
    ans={x['name']:int(x['d'])for x in csv.DictReader(open('tables/distance2-rows.csv'))if int(x['solved'])}
    ncases=steps=executed=0;seen=collections.Counter()
    for family in [0,1,2,3,4,5,6,7,8,9,10,11,12]:
        for j in [8,15]:
            name=f'distance{family:02d}{j:03d}';path=Path('inputs',name+'.txt')
            if name not in ans: continue
            ncases+=1;info=gen(path.read_bytes())
            for m in OPTIONS+['steady']:
                cmd=[os.getenv('EXTEND_EXE','build/xresolve'),str(path),m,'45431421','.6','0','7','1']
                o=subprocess.run(cmd,capture_output=True,text=True,check=True)
                r=parse(o.stdout);validate_case(info,r,m,(ans[name],),seconds=.6)
                executed+=1
                for w in r['windows']:
                    steps+=len(w['steps'])
                    seen.update(int(q[2]) for q in w['steps'] if q[1]>1)
    assert steps>0 and seen[5]>0
    print('previous cases',ncases,'runs',executed,'layers',steps,'joins',seen)
if __name__=='__main__':qa()
