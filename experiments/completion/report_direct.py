from confirmation import form
from report import write
from common import *
import statistics
def main():
    full=[json.loads(l) for l in (ROOT/'results/confirmation.jsonl').read_text().splitlines()]
    ref={(r['seed'],r['a']):r for r in full if r['method']=='numeric_guard'}
    data=[json.loads(l) for l in (ROOT/'results/direct_finish.jsonl').read_text().splitlines()]
    assert len(data)==64 and {(r['seed'],r['a']) for r in data}==set(ref)
    tr={q['w'] for q in json.loads((ROOT/'split.json').read_text())['train']['samples']}
    forms={s:form(s) for s,a in ref}
    for r in data:
        seed=r['seed'];a=r['a'];h,cols,perm=forms[seed]
        assert bool(r['word'])==bool(ref[seed,a]['word']) and r['step']==ref[seed,a]['earliest']
        if not r['word']:assert r['path'] is None;continue
        route=[j+(j>=a) for j in r['path']];w=(1<<perm[a])^sum(1<<perm[i] for i in route)
        assert len(set(route))==len(route)==31 and xor_indices(cols,route)==cols[a]
        assert f'{w:050x}'==r['word'] and w.bit_count()==32 and all((w&v).bit_count()%2==0 for v in h)
    write('direct_summary.csv',[dict(starts=len(data),solved=sum(bool(r['word']) for r in data),training_words=sum(r['word'] in tr for r in data),
                hits_30us=sum(bool(r['word']) and r['ns']<=30000 for r in data),median_ms=round(statistics.median(r['ns'] for r in data)/1e6,3))])
if __name__=='__main__':main()
