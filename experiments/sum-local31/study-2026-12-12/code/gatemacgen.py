from pathlib import Path
from xmake import replace as sub
def main():
    s=Path("bandmac.py").read_text()
    s=sub(s,'from coveraudit import gen','from coveraudit import gen\nfrom gateverify import pins')
    s=sub(s,'and sum(spectrum.values())==(1<<d)','and sum(spectrum.values())in(0,1<<d) and sum(map(abs,spectrum.values()))<=1<<d')
    s=sub(s,'assert 0<=x<=m and c>0','assert 0<=x<=m and c!=0')
    a=s.index('def enumerator(');b=s.index('    app.stdin.write',a)
    s=s[:a]+'''def enumerator(app,cols,step,extra,target):
    m=len(cols);rows=orthogonal(tuple(cols)+tuple(extra));d=len(rows)
    text=f'{m} {d}'
    mask=(1<<m)-1
    for y in rows:
        bit=((y>>m)&target).bit_count()%2
        text+=' '+str(bit)+' '+' '.join(format(((y&mask)>>j)&((1<<64)-1),'x')for j in range(0,m,64))
'''+s[b:]
    s=sub(s,"exe='build/dual_hist'","exe='build/signed_hist'")
    s=sub(s,'for j,t,mode,p,B,skipped,build,look,comp,match,tests,peak,cert,lower,timer in win[\'steps\']:','for idx,(j,t,mode,p,B,skipped,build,look,comp,match,tests,peak,cert,lower,timer) in enumerate(win["steps"]):')
    s=sub(s,'if j not in local:', '''R,target=pins(win,idx,V)
                            ptr=(j,tuple(R),target)
                            if ptr not in local:''')
    s=sub(s,'key=tuple(sorted(V[x-1]for x in u))','key=(tuple(sorted(V[x-1]for x in u)),tuple(R),target)')
    s=sub(s,'enumerator(app,key,min(16,m))','enumerator(app,key[0],min(16,m),R,target)')
    s=sub(s,'assert c==m-s','assert c==m-s+len(R)')
    s=s.replace('local[j]','local[ptr]')
    Path('gatemac.py').write_text(s)
if __name__=="__main__":main()
