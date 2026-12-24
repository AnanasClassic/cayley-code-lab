"""Record reproducibility of two local builds of the same solver on Linux."""
from pathlib import Path
import subprocess,hashlib,sys,json,re
def fingerprint(x):
    data=x.read_bytes()
    text=subprocess.check_output(['readelf','-SW',str(x)],text=True)
    windows={}
    for s in text.splitlines():
        p=re.match(r'^\s*\[\s*\d+\]\s+(\S+)\s+\S+\s+\S+\s+([0-9a-fA-F]+)\s+([0-9a-fA-F]+)',s)
        if p:
            name,a,l=p.groups();a,l=int(a,16),int(l,16)
            if name in ('.comment','.note.gnu.build-id','.text'):
                windows[name]=[a,l,hashlib.sha256(data[a:a+l]).hexdigest()]
    assert len(windows)==3
    return data,dict(file=str(x),size=len(data),sha256=hashlib.sha256(data).hexdigest(),sections=windows)
def compare(a,b):
    A,x=fingerprint(a);B,y=fingerprint(b)
    off=[j for j,(u,v)in enumerate(zip(A,B))if u!=v]
    def contains(j,r):return r[0]<=j<r[0]+r[1]
    normal={k:x['sections'][k][:2]for k in ('.comment','.note.gnu.build-id')if x['sections'][k][:2]==y['sections'][k][:2]}
    rest=[j for j in off if not any(contains(j,t)for t in normal.values())]
    return dict(first=x,second=y,differences=len(off)+abs(len(A)-len(B)),
        other=len(rest)+abs(len(A)-len(B)),examples=rest[:6],identical_text=x['sections']['.text']==y['sections']['.text'])
if __name__=='__main__':
    a,b=map(Path,sys.argv[1:])
    assert a!=b and sorted(x.name for x in a.iterdir())==sorted(x.name for x in b.iterdir())
    print(json.dumps({x.name:compare(x,b/x.name)for x in sorted(a.iterdir())},indent=2))
