"""Test launch, reuse and comparison using only a private temporary directory."""
import run, gzip, json, sys, tempfile, csv
from pathlib import Path
binary=Path(sys.argv[1]).resolve(); matrices=Path(sys.argv[2])
with tempfile.TemporaryDirectory()as td:
    home=Path(td);run.HERE=home;run.BASE=home/'BASE';run.TARGET=home/'results';run.EXE=binary
    run.BASE.mkdir();run.TARGET.mkdir()
    for f in ['local31.cpp','plan.json']:(home/f).write_bytes(Path(__file__).with_name(f).read_bytes())
    (run.BASE/'plan.json').write_bytes((matrices/'plan.json').read_bytes())
    plan,digest=run.load()
    ids=[i for i,h in plan['H'].items() if h['n']==4096 and i.endswith('-0')]
    assert len(ids)==3
    for i in ids:
        src=matrices/(i+'.txt.gz');path=run.BASE/(i+'.txt');path.write_bytes(gzip.decompress(src.read_bytes()))
        h=plan['H'][i]
        v=run.native(path,h,binary,180,72,2)
        args=(None,i,h,155503,2,digest)
        run.job(args)
        dst=run.TARGET/run.name(i,155503,run.METHOD);b=dst.read_bytes()
        run.job(args);assert b==dst.read_bytes()
        # Only fixtures for reader and accounting tests. No actual competitors are run.
        for m in ('SUM8192','Sisyphus'):
            a=json.loads(gzip.decompress(b));a.update(method=m,plan=run.SOURCE)
            (run.BASE/run.name(i,155503,m)).write_bytes(gzip.compress(json.dumps(a).encode()))
    test=dict(plan,H={i:plan['H'][i] for i in ids},seconds=2)
    run.compare(test,digest)
    rows=list(csv.DictReader((home/'summary.csv').open()))
    assert sum(row['ties']=='3'for row in rows)>=4
    print('pilot / deadlines / result verification / skip / comparison OK')
