from veilplan import *
def policy(high=3,passes=32,cap=12,percent=65,flags=61,walk=H,local=E):
    return suite(flags+256*high,passes,cap,percent,walk=walk,local=local)
def design():
    d={}
    for high in (0,1,3):
        for r in (12,24,40,64):
            for pct in (45,65):
                d[f'g{high}-{r}-{pct}']=policy(high,r,12,pct)
    for high in (0,3):
        for cap in (10,12,14):
            d[f'm{high}-{cap}']=policy(high,32,cap,65)
    for high in (2,5,7,9,11,15):
        d[f'q{high}']=policy(high)
    d.update({k:policy(3,32,12,65,walk=m)for k,m in (('corr',R),('log',A))})
    assert len(set(d.values()))==len(d)
    return d
def prep():
    label='addsdev'
    Q=json.load(open('veildev.json'))
    Path(label+'.json').write_text(json.dumps(Q,indent=2)+'\n')
    make(label,[x['id']for x in Q],[82718810,82718811],list(design().values()),1.2,81124801)
if __name__=="__main__":prep()
