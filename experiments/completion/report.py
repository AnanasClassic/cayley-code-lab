import csv,json,statistics,math
from collections import defaultdict
from common import *
def write(name,rows):
    with (ROOT/'results'/name).open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=rows[0],lineterminator='\n');w.writeheader();w.writerows(rows)
def report():
    data=json.loads((ROOT/'split.json').read_text())
    h,cols,perm=matrix();anchor_set=set();words=set();sample={}
    for phase,p in data.items():
        anchors=set(p['anchors']);assert not anchors&anchor_set;anchor_set|=anchors
        for q in p['samples']:
            a=q['a'];w=int(q['w'],16);route=q['route']
            assert a in anchors and q['w'] not in words
            assert len(route)==len(set(route))==31 and a not in route
            assert xor_indices(cols,route)==cols[a] and ((1<<perm[a])^sum(1<<perm[i] for i in route))==w
            assert w.bit_count()==32 and all((w&r).bit_count()%2==0 for r in h)
            words.add(q['w']);sample[q['w']]=q
    assert len(anchor_set)==100
    train={q['w'] for q in data['train']['samples']}
    chosen=json.loads((ROOT/'chosen.json').read_text());summary=[];paired=[]
    for phase in ('validation','test'):
        seen=set();groups=defaultdict(list)
        for ln in (ROOT/f'results/{phase}.jsonl').open():
            r=json.loads(ln);s=r['a'];d=r['d'];m=r['method']
            key=(m,s,r['control'])
            assert key not in seen;seen.add(key)
            assert s in data[phase]['anchors'] and r['seen_training']==(r['word'] in train)
            if d==8:assert sample[r['control']]['a']==s and r['control'] in {q['w'] for q in data[phase]['samples']}
            if r['word']:
                route=[j+(j>=s) for j in r['path']];assert len(route)==len(set(route))==d
                pref=[] if d==31 else sample[r['control']]['route'][:-8]
                w=1<<perm[s]
                for i in pref+route:w^=1<<perm[i]
                assert w==int(r['word'],16) and w.bit_count()==32 and all((w&v).bit_count()%2==0 for v in h)
                if d==8:assert r['word']==r['control'] and r['retained'][-1]>0
            else:assert r['path'] is None
            groups[m,d].append(r)
        assert len(seen)==(192 if phase=='validation' else 624)
        for (m,d),rs in sorted(groups.items()):
            summary.append(dict(phase=phase,method=m,steps=d,n=len(rs),solved=sum(bool(r['word']) for r in rs),
                                unique_solutions=len({r['word'] for r in rs if r['word']}),training_words=sum(r['seen_training'] for r in rs),
                                fourth_step_survival=sum(r['retained'][3]>0 for r in rs) if d==8 else '',
                                hits_30us=sum(bool(r['word']) and r['ns']<=30000 for r in rs),median_ms=round(statistics.median(r['ns'] for r in rs)/1e6,3)))
            if phase=='test':
                for ref in ('hamming','completion'):
                    if ref==m:continue
                    other={(r['a'],r['control']):bool(r['word']) for r in groups[ref,d]}
                    wins=losses=0
                    for r in rs:
                        x=bool(r['word']);y=other[r['a'],r['control']]
                        wins+=x and not y;losses+=y and not x
                    paired.append(dict(method=m,ref=ref,steps=d,wins=wins,losses=losses))
    write('summary.csv',summary);write('paired.csv',paired)
if __name__=='__main__':report()
