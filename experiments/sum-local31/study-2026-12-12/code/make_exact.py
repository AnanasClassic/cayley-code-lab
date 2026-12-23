"""Build the exact benchmark from two local archives and Kasai's published arrays."""
from pathlib import Path
import json,zipfile,prepare as io
def lifted(E,z):
    return ''.join(''.join(''.join('1' if (j+t)%z==i else '0' for j in range(z)) for t in layer)+'\n' for layer in E for i in range(z)).encode()
def write(name,raw,z,order=3):
    out=Path('exact-data');out.mkdir(exist_ok=True)
    a=raw.decode().splitlines(); m=len(a[0])//z
    E=[[next(i for i in range(z) if a[l*z+i][b*z]=='1') for b in range(m)] for l in range(order)]
    assert lifted(E,z)==raw
    sp=[[j for j,c in enumerate(v) if c=='1'] for v in a]
    (out/(name+'.json')).write_text(json.dumps(dict(schema='cssdist.code.v1',name=name,n=m*z,hx=sp,hz=[],cyclic_period=z)))
    (out/(name+'.cpm')).write_text('CPM_CSS_V1\n'+name+f' {z} {m} {order} 0\n'+''.join(' '.join(map(str,row))+'\n' for row in E))
    return E
def main():
    q=Path('qc');q.mkdir(exist_ok=True)
    f=zipfile.ZipFile("source/matrices.zip")
    ref={r["id"]:r for r in json.loads(zipfile.ZipFile("source/benchmarks.zip").read('benchmarks.json'))}
    s=[]
    for path in f.namelist():
        if 'H_sparse' not in path:continue
        raw=f.read(path); name=path.split('/')[0]
        b=f.read(name+'/H.txt')
        assert io.canonical(raw)==io.canonical(b)
        assert io.digest(b)==ref[name]['H_sha256']
        z=len(raw.splitlines()[0])//5
        (q/(name+".txt")).write_bytes(raw)
        write(name,raw,z)
        s.append(dict(name=name,z=z,n=5*z,k=ref[name]['k'],prior=ref[name]['reference'],prior_exact=ref[name]['exact'],sha256=io.digest(raw),rref=io.canonical(raw)[2]))
    (q/"manifest.json").write_text(json.dumps(s,indent=2)+'\n')
    print(len(s),'H_sparse same row spaces as published systematic checks')
    other=[]
    for u in json.load(open("source/kasai.json")):
        j,m,z=u['J'],u['L'],u['P']
        name=f'K{j}{m}';raw=lifted(u['E'],z);(q/(name+'.txt')).write_bytes(raw)
        assert write(name,raw,z,j)==u['E']
        n,r,h=io.canonical(raw);assert n==u['n'] and n-r==u['k']
        other.append(dict(name=name,z=z,n=n,k=n-r,prior=u['d_upper'],lower=u['d_lower'],prior_exact=u['d_upper']==u['d_lower'],sha256=io.digest(raw),rref=h))
    (q/"extra.json").write_text(json.dumps(other,indent=2)+'\n')
if __name__=='__main__':main()
