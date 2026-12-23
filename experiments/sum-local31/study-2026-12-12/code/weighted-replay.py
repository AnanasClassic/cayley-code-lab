"""Rerun a complete matrix / seed or one selected arm. No result file is changed."""
from pathlib import Path
import sys,os,subprocess,tempfile,json,time,platform,argparse,gzip
from check import META,verify,parse
def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('panel',choices='bundledev bundlehold guardhold localdev localhold costdev costhold protecthold'.split())
    parser.add_argument('group',type=int,help='zero-based row of groups in results/PANEL/plan.json')
    parser.add_argument('--arm',type=int,action='append',help='zero-based method index, repeatable')
    parser.add_argument('--bases',type=int,default=0,help='replace wall limit with a chosen basis count for debugging')
    parser.add_argument('--list',action='store_true')
    a=parser.parse_args()
    if not __debug__:raise SystemExit('run without -O')
    folder=Path('results',a.panel)
    plan=json.loads((folder/'plan.json').read_bytes())
    if not 0<=a.group<len(plan['groups'])or a.bases<0:parser.error('range')
    H,seed,order=plan['groups'][a.group]
    META.update({q['id']:q for q in json.load(open(a.panel+'.json'))})
    orig=json.loads(gzip.decompress((folder/f'{a.group:05d}.json.gz').read_bytes()))
    assert [row['method']for row in orig['rows']]==order and(orig['name'],orig['seed'])==(H,seed)
    cap=plan['seconds'];print(H,seed,'seconds',cap,'basis override',a.bases or 'none',flush=True)
    ids=a.arm or list(range(len(order)))
    if not all(0<=idx<len(order)for idx in ids):parser.error('arm index')
    if a.list:
        for i in ids:print(i,order[i])
        return
    if hasattr(os,'sched_getaffinity'):
        cpus=os.sched_getaffinity(0);os.sched_setaffinity(0,{min(cpus)})
        print('logical CPU',min(cpus))
    else:print('Warning: no CPU affinity available')
    def target(m):
        if a.panel=='protecthold':return 'protect',m.startswith('z-'),m.removeprefix('z-')
        key=m[0];scalar=key=='z'
        if scalar:key={'b':'w','l':'t','c':'c'}[a.panel[0]]
        return {'w':'bundle','t':'locks','g':'guards','c':'costrecords','b':'blendmeter'}[key],scalar,key+m[1:]
    targets=sorted({target(order[i])[:2]for i in ids})
    env=os.environ.copy()
    for q in ('FLOOR_WORK','VALIDATE'):env.pop(q,None)
    if a.panel in ('costhold','localhold','bundlehold')and not a.bases:env['FLOOR_WORK']='1'
    if a.bases:env['VALIDATE']='1'
    with tempfile.TemporaryDirectory()as d:
        native=platform.machine().lower()in('x86_64','amd64')
        bins={}
        for src,scalar in targets:
            binary=Path(d)/(src+str(int(scalar)))
            bins[src,scalar]=str(binary)
            flags=['-march=native'] if native else ['-mcpu=native']
            if scalar:
                flags+=['-DSCALAR','-fno-tree-vectorize']
                if native:flags+=['-mno-avx512f','-mno-avx2','-mpopcnt']
            subprocess.run([os.environ.get('CXX','c++'),'-O3','-std=c++17',*flags,src+'.cpp','-o',str(binary)],check=True)
        for i in ids:
            src,scalar,method=target(order[i])
            h=Path('inputs',H+'.txt');h.read_bytes()
            # System monotonic clock shared with the Linux binary for end-to-end trials.
            start=time.clock_gettime(time.CLOCK_MONOTONIC)
            cmd=[bins[src,scalar],str(h),method,str(seed),str(cap if not a.bases else 3600),str(start),str(a.bases)]
            data=subprocess.check_output(cmd,text=True,env=env)
            wall=time.clock_gettime(time.CLOCK_MONOTONIC)-start
            ev=parse(data);verify(H,ev)
            m=next(x.split()for x in data.splitlines()if x.startswith('S '))
            if a.bases:assert int(m[1])==a.bases
            live=[e for e in ev if a.bases or e[0]<=cap]
            past=[e for e in orig['rows'][i]['events']if e[0]<=cap]
            assert live and past,(i,H)
            print(json.dumps(dict(arm=i,method=order[i],bases=int(m[1]),wall=wall,best=live[-1][1],
                  archived_at_wall=past[-1][1],support=live[-1][2])),flush=True)
if __name__=='__main__':main()
