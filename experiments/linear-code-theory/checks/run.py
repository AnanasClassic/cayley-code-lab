"""Reproduce all checks with the standard Python library. Archives are only read."""
from __future__ import annotations
import argparse, json
from pathlib import Path
import bases, certify, four, inputs, pairs, parameters, queries, order, firsthit, discrete


ROOT=Path(__file__).resolve().parents[1]


def content(x):
    return json.dumps(x,ensure_ascii=False,indent=2,sort_keys=True)+'\n'


def main():
    if not __debug__:
        raise SystemExit("These checks require assertions. Run without -O.")
    cli=argparse.ArgumentParser()
    cli.add_argument('--write',action='store_true',help='Write new results rather than compare.')
    cli.add_argument('--source',type=Path,default=None,
        help='Optional original source archive. If absent only independent tests run.')
    ns=cli.parse_args()
    if ns.source is None:
        ns.source=ROOT/'linear-bounds.zip'
    elif not ns.source.is_file():
        cli.error(f"Missing --source file: {ns.source}")
    d=ROOT/'results'
    if ns.write:
        d.mkdir(exist_ok=True)
    parts={'pairs':pairs.run(), 'bases':bases.run(), 'four':four.run(),
           'certificates':certify.run(), 'queries':queries.run(), 'order':order.run(), 'firsthit':firsthit.run()}
    parts['parameters']={'memory_curve':parameters.curve(),'tests':parameters.parameter_tests(),
                         'unit_cost':parameters.elementary_cost(),'rates':parameters.rates(),'integer_menu':discrete.run()}
    if ns.source.is_file():
        parts['inputs']=inputs.check_inputs(ns.source)
        parts['example']=parameters.finite_example(ns.source)
    else:
        print('Archive absent. Skipping inputs and example only.')
    rows=[]
    for row in parts['parameters']['memory_curve']:
        s=' & '.join(f'{row[key]:.9f}'.replace('.','{,}') for key in ('mu','p','a','E'))
        rows.append(s+r' \\')
    raw='\n'.join(rows)+'\n'
    tex=ROOT/'report'/'memory-rows.tex'
    if ns.write:
        tex.write_text(raw,encoding='utf-8')
    else:
        assert tex.read_text(encoding='utf-8')==raw
    for name,out in parts.items():
        path=d/(name+'.json')
        if ns.write:
            path.write_text(content(out),encoding='utf-8')
        else:
            expected=json.loads(path.read_text(encoding='utf-8'))
            def same(a,b):
                if isinstance(a,float) and isinstance(b,(float,int)):
                    return abs(a-b)<=2e-12*max(1,abs(a),abs(b))
                if isinstance(a,dict) and isinstance(b,dict):
                    return a.keys()==b.keys() and all(same(a[k],b[k]) for k in a)
                if isinstance(a,list) and isinstance(b,list):
                    return len(a)==len(b) and all(same(i,j) for i,j in zip(a,b))
                return a==b
            assert same(out,expected),name
        print(f'{name:16s} OK')
    print('Verified',len(parts),'result files and report/memory-rows.tex.')


if __name__=='__main__':
    main()

