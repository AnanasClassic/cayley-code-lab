"""Parity checks for a concatenated single-parity-check code with global constraints."""
from pathlib import Path
import collections,random,math,csv,json,sys,time,itertools,hashlib
import flatdistance as f
import twopass as tp

def make(seed,p,B,s,L):
    rng=random.Random(seed)
    N=p+1;n=B*N+L
    pi=rng.sample(range(n),n)
    blocks=[pi[i*N:(i+1)*N]for i in range(B)]
    tail=pi[N*B:]
    H=[block.copy()for block in blocks]
    info=[j for a in blocks for j in a[:-1]]
    outer=[rng.getrandbits(len(info))for _ in range(s+L)]
    for i,x in enumerate(outer):
        H.append(([tail[i-s]]if i>=s else [])+[info[j]for j in f.ones(x)])
    # Change the row representation. Every added row is a row of H.
    rng.shuffle(H)
    for i in range(0,len(H)-1,2):
        H[i]=sorted(set(H[i])^set(H[i+1]))
    rng.shuffle(H)
    return n,H,blocks,tail
def basis(G,order,cap=8):
    piv,edges,count=tp.sweep(G,order,cap)
    return len(piv),[tuple(sorted(e))for e in edges]
def policies(G,p,seed,cap=8,orders=6):
    n=len(G)
    rng=random.Random(seed+119055551)
    first=list(range(n))
    k,E=basis(G,first,cap)
    status=[0]*n
    for v in E:
        for i in v:status[i]=len(v)-1
    def add(order):
        d,ed=basis(G,order,cap)
        assert k==d
        return set(ed)
    out={'initial':set(E)}
    out['guided']=set(E)|add(sorted(first,key=status.__getitem__))
    out['reverse']=set(E)|add(reversed(first))
    s=set(E)
    for j in range(2,orders+1):
        s=s|add(rng.sample(range(n),n))
        out['i'+str(j)]=s
    # Position cutoffs are split evenly. No information about hidden labels is used.
    r=(p+1)//2+1
    s=set(E)
    for j in range(1,r):
        a=j*n//r;s=s|add(itertools.chain(range(a,n),range(a)))
    out['rotations']=s
    return out
def reorder(G,parts,seed):
    # The completion permutation is common to all tested directions and
    # independent of the orders used for structural recovery.
    P=random.Random(seed+1072133).sample(range(len(G)),len(G))
    inv=[0]*len(G)
    for i,j in enumerate(P):inv[j]=i
    return [G[i]for i in P],[sorted(inv[i]for i in a)for a in sorted(parts)],P
def solve_single(G,k,parts,seed,cap,states):
    A,found,P=reorder(G,parts,seed)
    x,tail=tp.certify(A,k,found,maxrank=8,steps=cap,max_states=states)
    x['support']=sorted(P[i-1]+1 for i in x['support'])
    return x
def width(G,k,parts,seed):
    A,s,P=reorder(G,parts,seed)
    xy=f.Span();q=0;inside=set()
    for part in s:
        for i in part:xy.add(A[i]);inside.add(i)
        q+=len(part)-1
    r=len(xy.basis);last=f.Span();single=[]
    for i,g in enumerate(A):
        if i not in inside:
            if xy.add(g)[0]:single.append(P[i])
            else:last.add(g)
    assert len(xy.basis)==k
    return q-r+len(last.basis),set(single)

def schedule():
    # 3 laws, 3 growing lengths, 3 local codes, 24 independent H per cell.
    seed=27407900
    for regime in ('tail','checks','both'):
        for p in (3,4,6):
            for B in (40,80,160):
                s,L={'tail':(0,B//4),'checks':(B//4,0),'both':(B//5,B//5)}[regime]
                for i in range(24):
                    seed+=1
                    yield seed,p,B,s,L,regime
def measured(case,do_dp=True):
    seed,p,B,s,L,regime=case
    n,H,blocks,T=make(seed,p,B,s,L)
    G,k,_=f.generator(n,H);assert k==B*p-s
    true=set(tuple(sorted(v))for v in blocks)
    data=[]
    methods=policies(G,p,seed)
    complete=do_dp and regime=='tail'and B<=80
    for name,U in methods.items():
        assert U<=true,(case,name,len(U-true))
        missing=true-U
        if name=='guided':assert not missing,(case,len(missing))
        info=dict(seed=seed,p=p,B=B,s=s,L=L,regime=regime,n=n,k=k,method=name,
            missed=len(missing),width='',added='',weight='',lower='',exact='',transitions='',peak='',support='')
        if name in ('i2','guided','reverse','rotations','initial'):
            w,v=width(G,k,U,seed)
            h=sum(any(i in v for i in block)for block in missing)
            assert w==s+L+h,(case,name,w,s+L+h,len(missing))
            info.update(width=w,added=h)
            if complete:
                sol=solve_single(G,k,U,seed,400000,300000)
                assert sol['width']==w
                y={i-1 for i in sol['support']}
                assert sol['weight']==len(y)and y and min(y)>=0 and max(y)<n
                assert not any(sum(i in y for i in row)%2 for row in H)
                info.update(weight=sol['weight'],lower=sol['lower'],exact=int(sol['exact']),
                    transitions=sol['dp_steps'],peak=sol['peak'],support=' '.join(map(str,sol['support'])))
        data.append(info)
    if complete:
        low=max(z['lower']or 0 for z in data)
        high=min(z['weight']or n+1 for z in data)
        assert low<=high,(case,low,high)
    return data
def write(rows,dest):
    with open(dest,'w',newline='')as f0:
        w=csv.DictWriter(f0,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
def run(dest,offset=0):
    mode=int(offset)
    rows=[]
    for i,item in enumerate(schedule()):
        if mode and i%4!=mode-1:continue
        rows+=measured(item)
        if (i//(4 if mode else 1)+1)%(6 if mode else 24)==0:
            print(i+1,item,len(rows),flush=True);write(rows,dest)
    write(rows,dest)
def merge(dest,*sources):
    rows=[]
    for p in sources:rows+=list(csv.DictReader(open(p)))
    rows.sort(key=lambda v:int(v['seed']))
    assert len(set((v['seed'],v['method'])for v in rows))==len(rows)==len(list(schedule()))*9
    write(rows,dest)
if __name__=='__main__':
    if sys.argv[1]=='merge':merge(*sys.argv[2:])
    else:run(*sys.argv[1:])
