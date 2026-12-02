from confirmation import form
from report import write
from common import *
import statistics
def main():
    grouped={};forms=json.loads((ROOT/'confirmation_protocol.json').read_text())['forms']
    train={q['w'] for q in json.loads((ROOT/'split.json').read_text())['train']['samples']}
    corp={seed:form(seed) for seed in forms}
    for l in (ROOT/'results/confirmation.jsonl').read_text().splitlines():
        r=json.loads(l);seed=r['seed'];a=r['a'];name=r['method']
        h,cols,perm=corp[seed];key=(seed,a)
        assert a in random.Random(seed+1).sample(range(100,200),16) and key not in grouped.setdefault(name,{})
        grouped[name][key]=r
        if r['word']:
            path=[j+(j>=a) for j in r['path']];assert len(path)==len(set(path))==31 and xor_indices(cols,path)==cols[a]
            w=(1<<perm[a])^sum(1<<perm[i] for i in path)
            assert w.bit_count()==32 and f'{w:050x}'==r['word'] and all((w&v).bit_count()%2==0 for v in h)
        else:assert r['path'] is None
        assert r['seen_training']==(r['word'] in train)
    rows=[];paired=[]
    assert len(grouped)==6 and all(len(g)==64 for g in grouped.values())
    for name,g in grouped.items():
        rows.append(dict(method=name,runs=len(g),solved=sum(bool(r['word']) for r in g.values()),
                    hits_30us=sum(bool(r['word']) and r['ns']<=30000 for r in g.values()),
                    training_words=sum(r['seen_training'] for r in g.values()),opportunities=sum(r['earliest'] is not None for r in g.values()),
                    opportunity_lost=sum(r['earliest'] is not None and not r['word'] for r in g.values()),
                    median_ms=round(statistics.median(r['ns'] for r in g.values())/1e6,2),
                    solves_per_form=' '.join(str(sum(bool(r['word']) for (s,a),r in g.items() if s==seed)) for seed in forms)))
        for base in ('completion','random_tie','numeric'):
            if base==name:continue
            wins=losses=0
            for key,r in g.items():
                x=bool(r['word']);y=bool(grouped[base][key]['word']);wins+=x and not y;losses+=y and not x
            paired.append(dict(method=name,control=base,wins=wins,losses=losses))
    write('forms.csv',rows);write('forms_paired.csv',paired)
if __name__=='__main__':main()
