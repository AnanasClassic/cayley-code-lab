"""Supplementary checks with the exact same table layout forced on every join."""
from pathlib import Path
import math,csv,collections
import numpy as np
from panostats import ci,sign,write
from cutlib import exact
def main():
    label='mergehold'
    T=collections.defaultdict(dict)
    for r in csv.DictReader(open('tables/'+label+'-layers.csv')):
        T[r['build'],r['name'],r['seed'],int(r['t'])][r['method']]=r
    H=[];output=[]
    for arch in ['native','scalar']:
        picked=[(k,v)for k,v in T.items()if k[0]==arch]
        assert len(picked)==1280
        assert all(int(v['vol']['records'])==int(v['sweep-path']['records'])==exact(int(v['vol']['m']),k[-1])[1]for k,v in picked)
        for group in ('all','5','6','7','8','other','repeated','nohist'):
            for A,B in [('sweep-path','sweep-faces'),('sweep-path','sweep-fixed'),('bare-vol','bare-three'),('bare-vol','bare-one'),('parity','sweep-faces'),('vol','parity')]:
                if group=='nohist'and (A,B)!=('bare-vol','bare-three'):continue
                means=collections.defaultdict(list);sums=np.zeros(4)
                for k,v in picked:
                    t=k[-1];a,b=v[A],v[B];f=a['family']
                    if group=='nohist':
                        if int(a['hist'])+int(b['hist']):continue
                    elif group not in ('all',str(t),'repeated'if f=='repeated'else 'other'):continue
                    w1,w2=float(a['wall']),float(b['wall']);c1,c2=int(a['records']),int(b['records'])
                    means[k[1],f].append([math.log(w2/w1),math.log(c2/c1)]);sums+=np.array([w1,w2,c1,c2])
                X=np.array([np.mean(lst,axis=0)for lst in means.values()]);g=[key[1]for key in means]
                lo,hi=np.exp(ci(X,g,20000));rat=np.exp(X.mean(axis=0))
                row=dict(arch=arch,group=group,method=A,control=B,H=len(g),layers=sum(map(len,means.values())),geo=rat[0],lo=lo[0],hi=hi[0],W=sum(X[:,0]>0),L=sum(X[:,0]<0),
                         time_ratio=sums[1]/sums[0],record_geo=rat[1],record_ratio=sums[3]/sums[2])
                output.append(row)
                if group in ('all','nohist'):
                    print(arch,group,A,B,len(g),round(rat[0],5),*np.round([lo[0],hi[0],sums[1]/sums[0],rat[1],sums[3]/sums[2]],5),row['W'])
                if group=='all':
                    for (n,fam),x in zip(means,X):H.append(dict(arch=arch,method=A,control=B,name=n,family=fam,log_time=x[0],log_records=x[1]))
    write(label+'-layout',output);write(label+'-matrix',H)
if __name__=='__main__':main()
