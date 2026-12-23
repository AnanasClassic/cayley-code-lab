"""Independent spectral check of the finite weight and coverage certificates."""
from pathlib import Path
import subprocess,sys
import splitaudit
def transposed(p,B,L):
    col=list(splitaudit.sites(p,B,L))
    d=p-1;Q=1<<d
    u=col[Q-1::Q+1];assert len(u)==B
    return f'{B} {p}\n'+''.join(' '.join(str((v>>(d*i))&(Q-1))for i in range(B))+'\n'for v in u)
def check(path1,path2):
    H=list(splitaudit.examples())
    src1=''.join(splitaudit.description(p,B,L)for name,p,B,seed,L in H)
    src2=''.join(transposed(p,B,L)for name,p,B,seed,L in H)
    a=subprocess.check_output([path1],text=True,input=src1).splitlines()
    b=subprocess.check_output([path2],text=True,input=src2).splitlines()
    assert len(a)==len(b)==len(H)
    for (name,p,B,seed,L),u,v in zip(H,a,b):
        q=list(map(int,u.split()));w=list(map(int,v.split()))
        assert q[:6]+q[8:12]+q[14:18]==w,(name,q,w)
    print(len(a),'full cases matched by Walsh transforms, including active counts and multiplicities')
if __name__=='__main__':check(*sys.argv[1:])
