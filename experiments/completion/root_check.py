from common import *
from prepare import rref
from report import write
from confirmation import form
def certificate(s,a,cols):
    options=[(s.bit_count(),-1,s)]+[(1+(s^col).bit_count(),j,s^col) for j,col in enumerate(cols[100:],100) if a!=j]
    return min(options)
def analyze():
    split=json.loads((ROOT/'split.json').read_text())
    seeds=json.loads((ROOT/'confirmation_protocol.json').read_text())['forms']
    configs=[('test',-1,matrix(),split['test']['anchors'])]+[('forms',s,form(s),random.Random(s+1).sample(range(100,200),16)) for s in seeds]
    rows=[]
    for group,seed,(h,cols,perm),anchors in configs:
        for a in anchors:
            root=cols[a];initial=certificate(root,a,cols)[0]
            options=[]
            for j,col in enumerate(cols):
                if a==j:continue
                k,last,rest=certificate(root^col,a,cols);options.append((1+k,j,last,rest))
            length,first,last,residual=min(options)
            mask=(1<<a)^(1<<first)^residual
            if last>=0:mask^=1<<last
            w=sum(1<<p for i,p in enumerate(perm) if mask>>i&1)
            assert w.bit_count()>=32 and w>>perm[a]&1 and all((w&r).bit_count()%2==0 for r in h)
            rows.append(dict(group=group,seed=seed,anchor=a,root_bound=initial,after_one_bound=length,weight=w.bit_count(),word=f'{w:050x}'))
    write('initial_completions.csv',rows)
    for group in ('test','forms'):
        g=[r for r in rows if r['group']==group]
        print(group, len(g),sum(r['root_bound']<=31 for r in g),sum(r['after_one_bound']<=31 for r in g))
if __name__=='__main__':analyze()
