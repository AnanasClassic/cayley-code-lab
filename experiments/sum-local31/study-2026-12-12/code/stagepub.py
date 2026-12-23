from pathlib import Path
import tarfile,sys,json,hashlib
P=Path;root=P(sys.argv[1])
store=P('external-c')
def archive(tag,specs):
    manifest={};dest=store/(tag+'.tar.gz')
    if dest.exists():
        with tarfile.open(dest)as f:
            for t in f:
                assert t.isfile()
                manifest[t.name]=hashlib.sha256(f.extractfile(t).read()).hexdigest()
    else:
        with tarfile.open(dest,'x:gz')as f:
            for q,name in specs:
                assert q.is_file()and not q.is_symlink() and name not in manifest
                f.add(q,arcname=name)
                manifest[name]=hashlib.sha256(q.read_bytes()).hexdigest()
    rec=store/(tag+'.manifest')
    data=json.dumps(manifest,sort_keys=True,indent=2)+'\n'
    if rec.exists():assert data==rec.read_text()
    else:rec.write_text(data)
    print(tag,len(manifest),dest.stat().st_size)
if __name__=='__main__':
    a=[];sat=root/'CASHWMaxSAT-CorePlus/code'
    for k in ('cashwmaxsatcoreplus','cominisatps'):
        u=sat/k
        for p in sorted(u.rglob('*')):
            t=p.relative_to(sat)
            if set(t.parts)&{'build','doc','Examples'}or p.is_symlink()or not p.is_file():continue
            if (p.suffix in ('.cc','.h','.inl','.mk') or p.name in ('LICENSE','Makefile','README.md'))and p.name not in ('CryptoMSWrap.h','depend.mk'):a.append((p,str(t)))
    g=root/'gap-4.16.1/pkg/guava-3.23'
    a.extend((p,'ctjhai/'+p.name)for p in sorted((g/'src/ctjhai').glob('*'))if p.is_file()and p.suffix in ('.c','.h',''))
    a.append((g/'COPYING','ctjhai/COPYING'))
    a.append((root/'fix_sse.py','fix_sse.py'))
    archive('published',a)

