"""Independent standards and public LDPC examples, double-checked alist format."""
from pathlib import Path
import json,re,gzip,sys
from collections import Counter
from prepare import write_case,digest
def read_alist(p):
    data=p.read_bytes()
    if data[:2]==b'\x1f\x8b':data=gzip.decompress(data)
    lines=[list(map(int,l.split()))for l in data.strip().splitlines()]
    n,m=lines[0];x,y=lines[1];dc,dr=lines[2:4]
    assert len(dc)==n and len(dr)==m and max(dc)<=x and max(dr)<=y and min(dc)>0 and min(dr)>0
    assert len(lines)==n+m+4
    a=[int(0)for _ in range(m)]
    for i,arr in enumerate(lines[4:4+n]):
        assert 0<=min(arr)<=max(arr)<=m and sum(v!=0 for v in arr)==dc[i]
        for j in arr:
            if j:
                assert a[j-1]>>i&1==0
                a[j-1]|=1<<i
    for j,row in enumerate(lines[4+n:]):
        assert len(row)>0 and 0<=min(row)<=max(row)<=n
        assert sum(v!=0 for v in row)==dr[j]==a[j].bit_count()
        assert a[j]==sum(1<<(i-1)for i in row if i)
    return ''.join(f"{r:0{n}b}"[::-1]+"\n" for r in a).encode(),dc,dr
def family(name):
    if name.startswith('M_'):
        if '.55.'in name:return 'M5'
        if 'irReg'in name:return 'MPEG'
        return 'M3' if '1A4'not in name else 'M14'
    for k,f in [('wimax','802.16e'),('wifi','802.11n'),('wigig','802.11ad'),('ieee_802_11ad','802.11ad'),('WRAN','802.22'),('CCSDS','CCSDS'),('ITU','ITU'),('Tanner','Tanner')]:
        if k in name:return f
    raise ValueError(name)
def reference(name,f,n,m):
    src=json.loads(Path('source/kaist-targets.json').read_text())
    refs=[r for r in src if r['standard']==f and r['n']==n]
    if not refs:return None
    rates={s:int(n*f1//f2)for f1,f2,s in [(1,2,'1/2'),(2,3,'2/3'),(3,4,'3/4'),(5,6,'5/6'),(5,8,'5/8'),(13,16,'13/16')]}
    avail=[r for r in refs if rates[r['rate'].split()[0]]==n-m and (len(r['rate'].split())==1 or r['rate'][-1]in name.split('_')[-1])]
    assert len(avail)==1,(name,len(avail),n,m)
    return avail[0]
def study():
    q=[];report=[]
    archive=Path('source/alists')
    previous={v['rref_sha256']:v['id']for v in json.load(open('manifest.json'))}
    for i,(url,file) in enumerate(json.load(open('source/external-urls.json')).items()):
        path=archive/file
        h,col,row=read_alist(path);n=len(col);m=len(row)
        f=family(file);ref=reference(file,f,n,m)
        name='ext'+f'{i:03d}'
        write_case(q,name,h,'public69',f,url,ref['d']if ref else None,'CoCoA'if ref else 'unlabeled')
        v=q[-1];r=n-v['k']
        period=ref['Z']if ref else None
        cyclic=None
        if period:
            # Is simultaneous blockwise translation an automorphism of the *checks*?
            s=set(h.splitlines());z=period
            cyclic=all(b''.join(a[t+z-1:t+z]+a[t:t+z-1]for t in range(0,n,z))in s for a in s)
        assert v['n']==n and r<=640 and min(row)>=2
        v.update(file=file,file_sha256=digest(path.read_bytes()),J=round(sum(col)/n),L=round(sum(row)/m),col=dict(Counter(col)),checks=dict(Counter(row)),period=period,cyclic=cyclic,ref=ref,earlier=previous.get(v['rref_sha256']))
        if ref and not cyclic:print(file,'requires verification of coordinate ordering')
        if r>512 or v['earlier']:print(name,file,'rank',r,'earlier',v['earlier'])
    Path('public69.json').write_text(json.dumps(q,indent=2)+'\n')
    print(len(q),Counter(v['family']for v in q),sum(bool(v['ref']) for v in q))
if __name__=='__main__':study()
