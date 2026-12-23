from mixedplan import mixed
import json
from launch import make
def option(l=30,t=45,p=0,s=128,f=1,tau=12,r=2048,y=0,g='a'):
    return f'x{g}-{l}-{t}-{p}-{s}-{f}-{tau}-{r}-{y}'
def run():
    ids=[v['id']for v in json.load(open("mixdev.json"))]
    choices=[mixed(l=150,y=3),mixed(c=0,y=1),option(),option(l=0,t=0,p=4)]
    choices += [option(l=l,t=t,p=p)for l,t,p in [(22,45,0),(40,45,0),(50,45,0),(30,45,4),(40,45,4),(50,25,0),(50,30,4),(30,60,0),(35,70,4),(24,80,0)]]
    choices += [option(y=y)for y in range(1,7)]
    choices += [option(r=128),option(r=512),option(r=8192),option(s=72,f=3,tau=10,g='d'),option(s=224)]
    make('tempdev',ids,range(54813128,54813130),choices,1.5,414802)
if __name__=="__main__":run()
