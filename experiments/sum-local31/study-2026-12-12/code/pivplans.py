from spdesign import names,P,S
from launch import make
from pathlib import Path
import json
def option(b=75,rule=0,t=1,s=72,f=1,tau=12,re=2048,y=0,g='a'):
    return f'p{g}-{b}-{rule}-{t}-{s}-{f}-{tau}-{re}-{y}'
def first():
    table=json.load(open('spdev.json'))
    allnames=[d['id']for d in table]
    modes=[P,'ta-75-0-72-0-13-50-2048','td-75-0-72-0-10-50-2048','i-4-10-0-0']
    modes+=[option(f=f)for f in (0,1,3,5,9,17)]
    modes+=[option(b=b,s=s) for b,s in ((50,192),(60,128),(65,160),(75,192),(90,224),(100,320))]
    modes+=[option(rule=h,t=6,s=16)for h in (1,2,3,4)]
    modes+=[option(rule=4,t=6,s=s)for s in (8,32)]
    modes+=[option(tau=t,g='d',f=f)for t,f in ((8,1),(10,1),(10,3),(10,5))]
    modes+=[option(y=i)for i in (1,2,3,4,5)]
    make('piv1',allnames,range(47274331,47274334),modes,2,410321)
if __name__=="__main__":first()
