from shared import *
from database import old,pat
import math
z=zipfile.ZipFile(CACHE/'15m/cyclicCodeDatabase-2026-12-20.zip');i,n,k,d,g,t=old()[39007];assert n==257 and k==129
with z.open('cyclicCodeDatabase.txt')as f:
 f.seek(z.getinfo('cyclicCodeDatabase.txt').file_size-250000);ln=next(x for x in f if x.startswith(b'[257, 129, '));q=pat.fullmatch(ln.rstrip());newg=int(q[4],8)
assert int(q[3])==d
p=next((m for m in range(1,n) if math.gcd(n,m)==1 and rem(sum(1<<((j*m)%n)for j in range(n)if g>>j&1),newg)==0),None)
a=dict(row=i,old_octal=oct(g)[2:],new_octal=oct(newg)[2:],multiplier=p,n=n,k=k,d=d);print(a);dump(V/'multiplier257.json',a)
