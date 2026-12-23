"""Optional check of the supplied PDF against the numerical JSON files (pypdf)."""
from fractions import Fraction
import hashlib
import json
from pathlib import Path
import sys
from pypdf import PdfReader


ROOT=Path(__file__).resolve().parents[1]


def result(name):
    return json.loads((ROOT/'results'/(name+'.json')).read_text(encoding='utf-8'))


def num(x,digits):
    return f'{float(Fraction(x)):.{digits}f}'.replace('.',',')


def verify(path):
    pdf=PdfReader(path)
    assert len(pdf.pages)>0
    names=pdf.named_destinations
    texts=[]
    links=[]
    internal=0
    for i,page in enumerate(pdf.pages,1):
        s=page.extract_text()
        assert 'ДВОИЧНЫЕ ЛИНЕЙНЫЕ КОДЫ' in s
        assert len(s)>500 and not any(q in s for q in ('??','\x00','\ufffd')),i
        assert f'{i}/{len(pdf.pages)}' in ''.join(s.split())[-10:]
        texts.extend(''.join(line.split()) for line in s.splitlines())
        for ref in page.get('/Annots',[]):
            a=ref.get_object().get('/A',{})
            if a.get('/S')=='/GoTo':
                assert a['/D'] in names,a['/D']
                assert 0<=pdf.get_destination_page_number(names[a['/D']])<len(pdf.pages)
                internal+=1
            if a.get('/S')=='/URI':
                assert a['/URI'].startswith('https://')
                links.append(a['/URI'])
    assert internal>=60 and len(set(links))>=10
    checked=0
    def row(values):
        nonlocal checked
        expect=''.join(str(x) for x in values)
        assert expect in texts,expect
        checked+=1
    p=result('parameters')
    for item in p['memory_curve']:
        row([num(item[x],9) for x in ('mu','p','a','E')])
    for item in p['rates'][2:7]:
        row([Fraction(item['rho']).limit_denominator(100)]+
            [num(item[k],8) for k in ('distance','p','E0','full_time','four_memory')])
    for cfg,item in result('firsthit')['table'].items():
        row(cfg.split(',')+[num(item[x],6) for x in ('visit','block','independent_block')]+
            [item['median'],num(item['mean'],3),num(item['mean_M_total'],3)])
    for item in result('example'):
        row([item['b'],item['S'], num(item['eta'],3),num(item['zero_key'],6),
             num(item['retain_after_split']*1000,3),round(item['expected_M']),round(item['expected_full'])])
    assert checked==19
    print(f'{len(pdf.pages)} pages, {internal} internal links, {len(set(links))} distinct external addresses, {checked} numerical rows OK')
    print('SHA-256',hashlib.sha256(path.read_bytes()).hexdigest())


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Run without -O.')
    f=ROOT/'pdf'/'linear-theory.pdf'
    if not f.is_file():
        f=ROOT/'output'/'pdf'/'linear-theory.pdf'
    verify(Path(sys.argv[1]) if len(sys.argv)>1 else f)

