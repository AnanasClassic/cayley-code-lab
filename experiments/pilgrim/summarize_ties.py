import csv,json,statistics,math
from common import *
def verify():
    h,cols,perm=matrix()
    data=[json.loads(l) for l in (ROOT/'results/ties.jsonl').read_text().splitlines()]
    names=['pilgrim','hamming','hamming_pilgrim','hamming_random']
    anchors=set(range(100,200))-{q['anchor'] for q in read_queries()}
    grouped={m:{} for m in names}
    for r in data:
        a=r['anchor'];m=r['method'];assert a in anchors and a not in grouped[m]
        grouped[m][a]=r
        if r['word'] is None:
            assert r['path'] is None
            continue
        ids=[int(i)+(int(i)>=a) for i in r['path']]
        assert len(ids)==len(set(ids))==31 and xor_indices(cols,ids)==cols[a]
        w=(1<<perm[a])^sum(1<<perm[i] for i in ids)
        assert f'{w:050x}'==r['word'] and w.bit_count()==32 and all((w&x).bit_count()%2==0 for x in h)
    for m in names:assert set(grouped[m])==anchors
    first=[json.loads(l) for l in (ROOT/'results/search.jsonl').read_text().splitlines()]
    output=[]
    for m in names:
        rs=list(grouped[m].values())
        output.append(dict(method=m,n=len(rs),solved=sum(bool(r['word']) for r in rs),
                           solved_within_30us=sum(bool(r['word']) and r['ns']<=30000 for r in rs),
                           median_ms=round(statistics.median(r['ns'] for r in rs)/1e6,3)))
    with (ROOT/'results/ties_summary.csv').open('w',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=output[0],lineterminator='\n');writer.writeheader();writer.writerows(output)
    print(output)
    for base in ['hamming','hamming_random']:
        count=[0,0]
        for a in anchors:
            x,y=[bool(grouped[m][a]['word']) for m in ['hamming_pilgrim',base]]
            if x!=y:count[int(y)]+=1
        print('only neural-tie, only '+base,count)
    for m in ['pilgrim','hamming']:
        extra=[r for r in first if r['method']==m and r['remaining']==31]
        allrows=extra+list(grouped[m].values())
        print('whole',m,len(allrows),sum(bool(r['word']) for r in allrows),statistics.median(r['ns'] for r in allrows)/1e6)
if __name__=='__main__':verify()
