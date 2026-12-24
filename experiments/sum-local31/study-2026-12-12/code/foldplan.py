from pathlib import Path
import json
from launch import make
def name(g='log',slots=1,o=2,pad=3,t=16,s=64,a=128,rr=2048,q=100,ratio=100,mode='hit'):
    return '-'.join(map(str,(mode,g,slots,o,pad,t,ratio,s,a,rr,q)))
def design():
    d={}
    for g in ('log','corr'):
        d[g]=f'hit-{g}'
        # Same basis path in each g. Address and table tests change independently.
        for slots,tau in [(1,13),(8,15),(32,16),(64,17)]:
            for o in (0,1,2,5):
                d[f'{g}-{slots}-{o}']=name(g,slots,o,3,tau)
            for o in (0,2):
                d[f'{g}-{slots}-{o}pure']=name(g,slots,o,0,tau)
                d[f'{g}-{slots}-{o}high']=name(g,slots,o,3,tau+3)
        for t in (64,256,512,1024):
            for e in (70,100,150):
                d[f'{g}-proposals{t}-{e}']=name(g,0,0,0,12,48,t,2048,e)
        for o in (2,3,4):
            d[f'{g}-short-{o}']=name(g,1,o,3,12,48)
        for rr in (256,512,8192):d[f'{g}-restart{rr}']=name(g,0,0,0,12,48,128,rr)
    d['rich']='hit-rich';d['plain']='hit-zero';d['impulse']='i-4-10-0-0'
    return d
def dev():
    cases=[x for j,x in enumerate(json.load(open("polhold.json")))if j%3==0]
    D=design();assert len(set(D.values()))==len(D)
    label="folddev";Path(label+'.json').write_text(json.dumps(cases,indent=2)+'\n')
    print(len(cases),len(D))
    make(label,[x['id']for x in cases],[37261892,37261893],list(D.values()),.72,956132810,rounds=0)
if __name__=="__main__":dev()
