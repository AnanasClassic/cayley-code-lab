"""Reference solution and audit of prior intervals on ITEM_BOUND."""
import packmeet as q,itemrun as trial
import csv,sys,random,collections,math
from pathlib import Path
import flatdistance as f
def stable(k,v):
    keys="weight lower listed stored power completed row_bound groups residual".split()
    return {k+'_'+x:v[x]for x in keys}
def run(exe,out):
    old=collections.defaultdict(list)
    for x in csv.DictReader(open('tables/item-bound.csv')):old[int(x['seed'])].append(x)
    rows=[];completed=0
    for i,case in enumerate(trial.cases()):
        seed,p,B,s,L=case
        n,H,G,T=trial.c.make(*case)
        rng=random.Random(seed+447871218)
        new=rng.sample(range(n),n);inverse=[0]*n
        for j,h in enumerate(new):inverse[h]=j
        A=[sorted(new[j]for j in row)for row in H]
        for j in range(len(A)-1):A[j]=sorted(set(A[j])^set(A[j+1]))
        rng.shuffle(A)
        pair=[]
        for W,rule,c in [(H,'shared',(2,1)),(A,'radius',(1,1))]:
            r=q.solve(n,W,policy=rule,colors=c,limit=50000000,power=23,maximum=12,exe=exe,validate=True)
            z=sorted([u-1 if W is H else inverse[u-1]for u in r['support']])
            assert len(z)==r['weight']and all(len(set(h)&set(z))%2==0 for h in H)
            r['support0']=' '.join(str(t+1)for t in z)
            pair.append(r)
        a,b=pair
        assert len(old[seed])==9
        low=max([a['lower'],b['lower']]+[int(u['lower'])for u in old[seed]])
        high=min([a['weight'],b['weight']]+[int(u['weight'])for u in old[seed]])
        assert low<=high
        completed+=low==high
        rows.append(dict(seed=seed,n=n,p=p,B=B,s=s,L=L,lower=low,weight=high,**stable('shared',a),**stable('radius',b),
          shared_support=a['support0'],radius_support=b['support0']))
        if (i+1)%12==0:
            print(i+1,completed,sum(u['shared_lower']==u['shared_weight']for u in rows),
               sum(u['radius_lower']==u['radius_weight']for u in rows),flush=True)
            trial.c.write(rows,out)
    for method in ('shared','radius'):
        print(method,'listed',sum(v[method+'_listed']for v in rows),'peak',max(v[method+'_stored']for v in rows),
              'exact',sum(v[method+'_weight']==v[method+'_lower']for v in rows))
    print('certificates',completed,'distribution',sorted(collections.Counter(v['weight']for v in rows if v['weight']==v['lower']).items()))
    for v in rows:
        if v['shared_lower']!=v['shared_weight']or v['radius_lower']!=v['radius_weight']:
            print('not both',v['seed'],v['shared_lower'],v['shared_weight'],v['radius_lower'],v['radius_weight'])
if __name__=='__main__':run(*sys.argv[1:])
