"""Separate sensitivity control for ACM CALGO 994.
Keep the full generator rows during counting. The upstream files are fetched
unmodified. Three explicit local edits in a temporary build are listed below.
GPLv3. This control is not the original distribution.
"""
from pathlib import Path
import tempfile,sys,subprocess,os,json
import calgo
from prepare import digest
from coveraudit import gen
def build(dst):
    calgo.build(dst)
    src=dst/'calgosrc'
    file=src/'generations.c'
    v=file.read_text().splitlines(keepends=True)
    for line in (543,817,865):
        s=v[line-1]
        assert s.lstrip().startswith('if( ')and '== kInput ) {'in s
        v[line-1]=s.replace('if( ','if( 0 && ')
    file.write_text('/* Local research variant, modified 2026-12-12. Preserve the full rows. */\n'+''.join(v))
    (src/'config.h').write_text('')
    binary=dst/'a994-full'
    subprocess.run(['gcc','-O3','-march=native','-fopenmp','-I'+str(src),*map(str,sorted(src.glob('*.c'))),'-lm','-o',str(binary)],check=True)
    print('full',digest(binary.read_bytes()),digest(file.read_bytes()),flush=True)
    # This case admits the elementary certificate d=2.
    path=Path('inputs/distance11009.txt')
    info=gen(path.read_bytes());n,h,g,cols=info
    check=[sum(1<<j for j,y in enumerate(h)if y>>i&1)for i in range(n)]
    assert min(check)>0 and check[34]==check[58]
    with tempfile.TemporaryDirectory(dir=dst)as tmp:
        G=calgo.matrix(info)
        for tag in ('scalar','avx2','full'):
            q=calgo.call(dst,Path(tmp),'A-'+tag+'-5-3-10',G,6.)
            print('regression distance11009',tag,q['status'],q['d'],flush=True)
            if tag=='full':assert q['d']==2
if __name__=='__main__':build(Path(sys.argv[1]))
