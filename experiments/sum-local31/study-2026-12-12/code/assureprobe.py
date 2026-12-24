import json,sys
from pathlib import Path
from certify import driver
from fractions import Fraction as F
from certcheck import test_log
if __name__=='__main__':
 for x in json.load(open('assuredev.json')):
    if int(x['id'][-2]) not in (0,1,3,5):continue
    rows=[]
    for tag in ('one','two','three','pick','best3'):
        f='inputs/'+x['id']+'.txt'
        q=driver(f,space=x['space'],D=x['D'],seed=34564411,pack=tag,extra=True,show=True,seconds=1.,alpha=F(1,100000),method='4:22')
        a,b,hit,u=test_log(q,f,known=x['rank_short']);assert not u
        rows.append((round(q['wall'],3),q['breadth'],q['projections'],q['unfinished'],q['final'][0]-x['rank_short'],int(q['reached'])))
    print(x['id'],x['n'],x['dim'],x['D'],*rows,flush=True)
