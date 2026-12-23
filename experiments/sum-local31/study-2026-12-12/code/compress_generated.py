"""Transparent macOS compression of byte-verified generated artifacts only."""
import os,stat,re,subprocess,tempfile,hashlib,sys
from pathlib import Path
base=Path(__file__).resolve().parent
assert __debug__ and base==Path.cwd()and base.name=='study'
labs=('rebuildhold foldhold starhold pointhold polhold allochold levelwork veilhold energetic diverse assurehold matlong pointdev pjoinhold mixnew spconfirm matfit protecthold costhold veildev blind guardhold pano tilehold matdev allocdev tablehold blendhold neighhold hidden localhold fair bundlehold panolong mixfar divfit spmore').split()
labs+=('long ext tune val mixdev localdev assuredev embed gatehold twinhold dev xhold dc rankhold inthold spdev small distance credit cisgrid uniadd cyclehold orbitrep mergehold lift pjoindev tangentdev harrisdev tiledev intdev layout arcdev mirrordev folddev costdev duodev braiddev sweeptest grid aiddev rebuilddev gatedev packhold addsdev mergedev pointprobe banddev joinfair pathdev allocprobe fourtest bundledev cycledev projdev atoms cross').split()
def checked_files(folder):
    assert folder.name in ('inputs','shown','tables')and folder.parent==base and folder.resolve()==folder
    for p in sorted(folder.glob('*')):
        if folder.name=='tables':
            if not (p.suffix=='.csv'and p.stem.split('-')[0]in labs):continue
        elif not (p.suffix in('.txt','.mtx')and any(re.fullmatch(a+r'[0-9]+',p.stem)for a in labs)):continue
        s=p.lstat()
        if not stat.S_ISREG(s.st_mode)or s.st_size<12000 or s.st_nlink!=1:continue
        if s.st_flags or s.st_uid!=os.getuid():continue
        assert p.resolve()==p and p.parent==folder
        yield p
def digest(p):
    with open(p,'rb')as a:return hashlib.file_digest(a,'sha256').digest()
def meta(s):
    return s.st_size,s.st_mtime_ns,s.st_mode,s.st_uid,s.st_gid
def run():
    write=sys.argv[1:]==['--compress']
    for name in ['shown','inputs','tables']:
        folder=base/name;paths=list(checked_files(folder))
        print(name,len(paths),round(sum(p.stat().st_blocks for p in paths)/2048,1),'MiB eligible',flush=True)
        if not write:continue
        count=total=0
        for j in range(0,len(paths),64):
            batch=paths[j:j+64]
            before={p:(p.lstat(),digest(p))for p in batch}
            with tempfile.TemporaryDirectory(prefix='compression-',dir=base.parent/'tmp')as temp:
                subprocess.run(['/usr/bin/ditto','--hfsCompression',*map(str,batch),temp],check=True)
                for p in batch:
                    s,sha=before[p];q=Path(temp)/p.name
                    t=q.lstat()
                    assert q.resolve()==q and t.st_nlink==1 and stat.S_ISREG(t.st_mode)
                    assert meta(s)==meta(t) and digest(q)==sha,(p,meta(s),meta(t))
                    cur=p.lstat()
                    assert cur.st_ino==s.st_ino and cur.st_nlink==1 and meta(cur)==meta(s) and digest(p)==sha and not cur.st_flags
                    if t.st_blocks>=s.st_blocks or not(t.st_flags&32):continue
                    q.replace(p)
                    assert p.lstat().st_ino==t.st_ino and digest(p)==sha
                    total+=s.st_blocks-t.st_blocks;count+=1
        print(name,count,'same bytes, released',round(total/2048,1),'MiB',flush=True)
if __name__=='__main__':run()
