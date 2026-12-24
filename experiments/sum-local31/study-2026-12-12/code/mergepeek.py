from pathlib import Path
import math,statistics as st,collections,json,gzip
def peek(label):
    folder=Path('results',label)
    plan=json.load(open(folder/'plan.json'))
    sizes=collections.defaultdict(list);counts=collections.Counter()
    for f in folder.glob('*.json.gz'):
        x=json.load(gzip.open(f));a=plan['groups'][int(f.name.split('.')[0])]
        if a['name'].startswith('xhold12'):continue
        timing=collections.defaultdict(list)
        for (_,sys,order),r in zip(a['schedule'],x['rows']):
            if sys!='native':continue
            for (i,key),y in zip(order,r):timing[i,key].append(y['wall']/y['reps'])
        for (i,m),v in timing.items():
            t=a['views'][i]['t']
            sizes[t,m].append(st.median(v));counts[m]+=1
    print(len(list(folder.glob('*.json.gz'))),'groups stored')
    print('relative to parity, 5,6,7,8, geomean, sum ms')
    for key in counts:
        a=[st.geometric_mean(sizes[t,key])for t in range(5,9)]
        r=[x/st.geometric_mean(sizes[t,'parity'])for t,x in enumerate(a,5)]
        print(key,*[round(x,3)for x in r+[st.geometric_mean(r),sum(sum(sizes[t,key])for t in range(5,9))*1000]])
if __name__=='__main__':peek('mergedev')
