from pathlib import Path
from kumardata import *
import inspect,coveraudit,prepare,panels,kumardata
import sys,zipfile,functools,shutil
root=Path("../../outputs")
file=root/'cyclic-census.zip'
def pack():
    data={}
    def add(name,v=None):
        if v==None:v=Path(name).read_bytes()
        if type(v)==str:v=v.encode()
        assert name not in data and v
        data[str(name)]=v
    for s in ("wide.hpp allocation.hpp packing.hpp blockwave.cpp gapcheck.cpp spectrum.cpp gapseries.cpp "
              "blockstats.py adjcheck.py blockcheck.py gapverify.py kumargroup.py kumar.json orbitcost.py").split():
        add(s)
    for s in ['inputs/kumar*.base','inputs/kumar*.series','inputs/kumar*.txt','results/kumar/*.json*','tables/kumar-*.csv','logs/gsi*-first.log','logs/gsi*-gap.log','logs/spec1??-*.log']:
        for path in sorted(Path('.').glob(s)):add(str(path))
    # Include mathematical data and a reference to the original source files.
    meta={}
    for n,(k,u,sha)in NAMES.items():
        g,d=generator(n);raw=('\n'.join(format(row,'x')for row in g)+'\n').encode()
        meta[n]=dict(n=n,k=k,u=u,sha=sha,source=URL+f'cert_{n}_{k}_u{u}.json',
                 g_sha=digest(raw),published_distance=d,blocks=[format((g[0]>>j)&((1<<k)-1),'x')for j in range(0,n,k)])
    add('generators.json',json.dumps(meta,indent=2)+'\n')
    add('coveraudit.py','\n'.join(inspect.getsource(v)for v in [coveraudit.gen,coveraudit.brute,coveraudit.rank]))
    add('kumardata.py',Path('census_data.py').read_text()+'\n'+'\n'.join(inspect.getsource(x)
        for x in (panels.rotate,panels.rawtext,panels.check_from_gen,prepare.digest,prepare.canonical,kumardata.inputs)))
    add('verify.py',Path('census_replay.py').read_text())
    add('README.md',Path('docs/CENSUS.md').read_text())
    if '--paper' in sys.argv:
        add('cyclic-census.pdf',(root/'cyclic-census.pdf').read_bytes())
        for s in ('style.tex','census.tex','cis-table.tex','cis-proof.tex','cis-rings.tex','cis-data.tex','cis-reps.tex'):
            add('tex/'+s,(Path('../paper')/s).read_bytes())
    for label in ('cisgrid','credit'):
        for g in ('tables/'+label+'-*.csv','inputs/'+label+'*.txt','results/'+label+'/*.json*'):
            for f in sorted(Path('.').glob(g)):add(str(f))
        for extra in (label+'.json','docs/'+label.upper()+'.md','docs/'+label.upper()+'.sha256'):
            add(extra)
    for x in ('credit.cpp creditlog.py creditcheck.py creditgen.py creditrun.py creditstats.py credit.sh '
              'cisplan.py cisnext.py cisstats.py cisrun.py cis.sh blockrun.py blockrun.sh onecore.py').split():
        add(x)
    def src(file,name):
        import ast
        s=Path(file+'.py').read_text()
        f=next(v for v in ast.parse(s).body if getattr(v,'name',None)==name)
        return ast.get_source_segment(s,f)+'\n'
    add('coverstats.py','import collections,numpy as np\n'+src('coverstats','bootstrap'))
    add('panostats.py','import numpy as np\n'+src('panostats','sign'))
    add('gateholdstats.py',src('gateholdstats','holm'))
    add('mergepanel.py','from pathlib import Path\nimport json\n'+src('mergepanel','fresh'))
    add('xmake.py',src('xmake','replace'))
    add('SHA256SUMS',''.join(digest(z)+'  '+s+'\n'for s,z in sorted(data.items())))
    with zipfile.ZipFile(file,'w',compression=zipfile.ZIP_DEFLATED,compresslevel=9)as f:
        for s,z in sorted(data.items()):
            info=zipfile.ZipInfo('cyclic-census/'+s,date_time=(2026,12,13,0,0,0))
            info.external_attr=0o100644<<16
            f.writestr(info,z,compress_type=zipfile.ZIP_DEFLATED,compresslevel=9)
    with zipfile.ZipFile(file)as f:assert f.testzip()==None
    print(file,len(data),file.stat().st_size,digest(file.read_bytes()))
if __name__=="__main__":pack()
