"""Join final evidence, bounds and outcomes using raw row numbers (UTF-8 BOM).
No guesses: only d_exact may be used as ground truth. No synthetic labels here.
Run without options for a read-only check, or --write in a fresh build.
"""
import collections, csv, io, sys
from pathlib import Path
R=Path(__file__).resolve().parents[1]

def tab(name):
    with (R/'data'/f'{name}.csv').open(encoding='utf-8-sig',newline='') as f:
        return list(csv.DictReader(f))

def make():
    evidence=tab('evidence_status');final=tab('final_intervals'); events=tab('outcomes')
    ids={str(i) for i in range(1,672)}
    assert len(evidence)==len(final)==671
    assert {t['row']for t in evidence}==ids=={t['row']for t in final}=={t['row']for t in events}
    intervals={t['row']:t for t in final}
    methods=['Linear','SUM','Sisyphus']; labels=['yes','no','unknown']
    runs=collections.defaultdict(dict); horizons=collections.defaultdict(list)
    for t in evidence: horizons[t['id']].append(float(t['seconds']))
    for t in events:
        key=(t['row'],t['method']);assert key[1] in methods and t['seed'] not in runs[key]
        v=intervals[key[0]];assert t['id']==v['id'] and t['proved_U']==v['proved_upper']
        w=int(t['weight']); hi=int(v['proved_upper']); assert w>=hi
        status=('no' if w>hi else 'yes' if v['exact'] else 'unknown'); assert status==t['outcome']
        runs[key][t['seed']]=(w,status)
    rows=[]
    for t in sorted(evidence,key=lambda s:int(s['row'])):
        i=t['row']; f=intervals[i]
        assert all(t[x]==f[x] for x in t.keys() & f.keys())
        assert (f['proved_lower']==f['proved_upper'])==(t['grade']=='A2')==bool(t['exact'])
        assert not t['exact'] or (t['exact']==f['proved_upper'] and t['certificate'])
        z={k:t[k]for k in 'row panel id parent seconds'.split()}
        z['last_cutoff']=int(float(t['seconds'])==max(horizons[t['id']]))
        z.update({k:t[k] for k in 'starts family n k redundancy rate density grade'.split()})
        z.update(d_exact=t['exact'],d_lower=f['proved_lower'],d_upper=f['proved_upper'],weight_multiple=f['weight_multiple'],
                 delta_exact=(int(t['exact'])/int(t['n']) if t['exact'] else ''),delta_lower=f['delta_L'],delta_upper=f['delta_U'],
                 d_reported=t['source_claim'],source=t['source'],source_row102=t['source_row102'],
                 lower_basis_initial=t['lower_basis'],lower_refinement=f['additional_check'],
                 word_upper_expanded=f['word_upper_expanded'],universal_upper=f['universal_upper'],certificate=t['certificate'])
        for method in methods:
            vals=runs[i,method]; assert len(vals)==int(t['starts']) and vals.keys()==runs[i,methods[0]].keys()
            assert abs(sum(w for w,_ in vals.values())/len(vals)-float(t[method+'_mean']))<1e-10
            z[method+'_mean']=t[method+'_mean']
            for label in labels:z[method+'_'+label]=sum(a==label for w,a in vals.values())
        z.update(sha256=t['sha256'],space=t['space']);rows.append(z)
    assert sum(t['last_cutoff']for t in rows)==611 and sum(bool(t['d_exact'])for t in rows)==56
    out=io.StringIO();w=csv.DictWriter(out,fieldnames=list(rows[0]),lineterminator='\n');w.writeheader();w.writerows(rows)
    return out.getvalue().encode('utf-8-sig')
if __name__=='__main__':
    if not __debug__:sys.exit('Disable -O')
    p=R/'data'/'SHAD_671.csv';data=make()
    if sys.argv[1:]==['--write']:p.write_bytes(data)
    elif sys.argv[1:]:sys.exit('Use no options to check, --write to create.')
    assert p.read_bytes()==data
    print('SHAD_671: 671 matched; last 611; 56 exact. Each row, method, seed and outcome checked.')
