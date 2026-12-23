"""Read-only comparison to the supplied archives. Python 3.10+."""
import csv, io, zipfile, hashlib, json, math, statistics
from collections import Counter
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
digest=lambda b: hashlib.sha256(b).hexdigest()
def check_inputs(z=ROOT/'linear-bounds.zip'):
    raw=z.read_bytes()
    assert digest(raw)=='a467fba7e7cdcfb1ebb091a31ca21d6a792412988c18c2d0d3617513f7f0e3ee'
    with zipfile.ZipFile(io.BytesIO(raw)) as ar:
        nchecked=0
        for ln in ar.read('checksums.sha256').decode().splitlines():
            ref,f=ln.split(maxsplit=1)
            assert digest(ar.read(f))==ref
            nchecked+=1
        tex=digest(ar.read('bounds.tex'))
        hits=list(csv.DictReader(io.StringIO(ar.read('hits.csv').decode())))
        with zipfile.ZipFile(io.BytesIO(ar.read('area600-research.zip'))) as aa:
            tab=lambda s:list(csv.DictReader(io.StringIO(aa.read('review/'+s+'.csv').decode())))
            capacity=tab('capacity')
            occupancy=tab('occupancy')
            assert 'sum-0-15-4' in aa.read('experiment.py').decode()
            simple=aa.read('sum8192.cpp').decode()
            model=aa.read('model.cpp').decode()
            assert 'slot[65536]' in simple and 'ids[65536]' in simple
            assert 'max_exp=20' in model and 'new Cell[1<<max_exp]' in model
            assert 'new int[1<<max_exp]' in model
            assert 'singles_pairs();prepare();' in aa.read('area.cpp').decode()
            trajectories=tab('runs')
            runs=len(trajectories)
            assert runs==600
            area=[z for z in trajectories if z['method']=='area']
            keys=lambda rows:Counter((z['id'],z['seed']) for z in rows)
            assert keys(area)==keys(hits)==keys(capacity)
            assert len(keys(area))==120
    menu=Counter()
    for row in capacity:
        s=int(row['area_first_slots'])
        if s>=int(row['coarse_slots']):menu[str(s//int(row['coarse_slots']))]+=1
        else:menu['1/'+str(int(row['coarse_slots'])//s)]+=1
    assert len(capacity)==len(hits)==120 and len(set(z['id'] for z in hits))==60
    assert all(v==2 for v in Counter(z['id'] for z in hits).values())
    assert all(int(z['hit'])==1 for z in hits)
    hits1=sum(int(z['hit']) and float(z['exposure'])<=1 for z in hits)
    assert hits1==79
    sizes=sum(int(z['one_threshold_slots'])==int(z['area_first_slots']) for z in capacity)
    exact=sum(int(z['all_params_match']) for z in capacity)
    assert sizes==120 and exact==114
    return dict(archive_sha256=digest(raw),contents_verified=nchecked,tex_sha256=tex,
                allocation_example=dict(sum_array_length=65536,area_array_length=1<<20,
                      sum_bytes_if_uint64_8_int_4=65536*(8+4),
                      area_extra_bytes_if_cell_16_int_4=(1<<20)*(16+4)),
                runs=runs,area_runs=len(hits),matrices=len(set(z['id'] for z in hits)),under_one=hits1,hit_fraction=hits1/len(hits),
                prediction=1-math.exp(-1),wall_ratio_median=statistics.median(float(z['wall_over_prediction']) for z in hits),
                slots_ratio=dict(menu),same_size=sizes,same_all_params=exact,
                examples_occupancy=[dict(bits=int(z['bits']),actual=float(z['mean_comparisons']),model=float(z['pred_comparisons']))for z in occupancy])
if __name__=='__main__':
    assert __debug__
    print(json.dumps(check_inputs(),indent=2))
