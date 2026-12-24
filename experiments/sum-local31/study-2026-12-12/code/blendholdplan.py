"""Closed four-class comparison. All matched controls follow the two trained treatments."""
from blendplan import *
def shape(j):
    n=300+7*j
    return n,round(n*[.34,.40,.48,.54,.60,.66][(j+4*(j//6))%6])
def configure(m,**arg):
    parts=m.split('-')
    for key,v in arg.items():
        parts['bin pad rule lanes width tau fifo keep ratio split steps'.split().index(key)]=str(v)
    return '-'.join(parts)
def arms():
    p=json.load(open('tables/blenddev-winners.json'))
    assert set(p)==set(grid())
    a={}
    for tag,cls in [('B','ball'),('D','direct')]:
        for d in (0,3):
            k=cls+str(d);assert p[k]in grid()[k]
            a[tag+str(d)]=p[k]
    for key in ('B','D'):
        m=a[key+'3']
        for d in (0,1,2):a[key+'-pad'+str(d)]=configure(m,pad=d)
        for d in (0,3):a[key+'-fresh'+str(d)]=configure(m,pad=d,keep=0)
        a[key+'-pad3']=m
        a[key+'-alt3']=configure(a[key+'0'],pad=3)
    for d in (0,3):
        a['C-pad'+str(d)]=configure(a['B3'],rule=0,pad=d)
        a['C-fresh'+str(d)]=configure(a['B3'],rule=0,pad=d,keep=0)
        a['old-B'+str(d)]=blend(1,6,3,18,d)
        a['old-D'+str(d)]=blend(0,4,4,19,d)
        a['old-C'+str(d)]=blend(0,6,3,18,d)
    for k in ('B3','B-pad0','C-pad3','D3','D-pad0','B0','D0'):
        a['scalar-'+k]=configure(a[k],bin='z')
    return a
def materialize():
    names=prepare('blendhold',762183218,DENSE,30,shape)
    a=json.load(open('blendhold.json'))
    print([(k,min(x[k]for x in a),max(x[k]for x in a))for k in ('n','k','r')])
    assert len(names)==300 and min(x['r']for x in a)>=80
def freeze():
    names=[v['id']for v in json.load(open('blendhold.json'))]
    methods=list(dict.fromkeys(arms().values()));print('variants',len(methods),len(methods)*900)
    make('blendhold',names,[8477451,8477452,8477453],methods,4,421818457)
if __name__=='__main__':
    if not Path('blendhold.json').exists():materialize()
    if Path('tables/blenddev-winners.json').exists():freeze()
