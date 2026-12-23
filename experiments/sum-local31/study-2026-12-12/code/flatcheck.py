"""Independent tests for flatdistance.py. No side information is passed to solve()."""
from pathlib import Path
import random,csv,json,tempfile,sys
import flatdistance as f
import splitaudit as s

def brute(n,rows):
    mat=[sum(1<<j for j in row)for row in rows]
    valid=[a for a in range(1,1<<n)if all((a&v).bit_count()%2==0 for v in mat)]
    return (len(valid)+1).bit_length()-1,min((a.bit_count()for a in valid),default=None)

def small():
    rng=random.Random(9200783)
    count=0;tg=0;dep=0;miss=0
    for n in range(1,14):
        for j in range(40):
            prob=(.06,.2,.4,.6,.87)[j%5]
            rows=[tuple(j for j in range(n)if rng.random()<prob)for i in range(rng.randrange(n+4))]
            if rows and j%2:rows.append(rows[0])
            k,d=brute(n,rows)
            for lim,h in [(3,2),(0,15)]:
                res=f.solve(n,rows,minimum=2,percent=rng.choice([60,80,100]),max_free=rng.randrange(5),limit=lim,layers=h)
                assert res['k']==k
                if k:
                    a=set(i-1 for i in res['support'])
                    assert len(a)==res['weight']and a and min(a)>=0 and max(a)<n
                    assert not any(len(a.intersection(v))%2 for v in rows)
                    assert res['lower']<=d<=res['weight']
                    assert res['exact']==(res['lower']==res['weight'])
                    if not lim:assert res['exact']
                else:assert res['weight']==None and res['exact']
                count+=1
    # Redundant local bases and nontrivial lifting fibers with repeated
    # positions, punctures and an unrelated tail. Build H ourselves.
    for k in range(4,12):
        for trial in range(20):
            G=[1<<i for i in range(k)]
            for j in range(4):
                base=[rng.randrange(1,1<<(k-rng.randrange(2)))for _ in range(3)]
                part=[x for x in f.expand(base)[1:]if rng.random()<.93]
                G.extend(part)
            G.extend(rng.randrange(1<<k)for i in range(5));G.extend([0,0])
            H=[[j,*f.ones(G[j])]for j in range(k,len(G))]
            perm=list(range(len(G)));rng.shuffle(perm)
            H=[[perm[x]for x in row]for row in H]
            D=min(sum((x&c).bit_count()%2 for c in G)for x in range(1,1<<k))
            for h in (1,2,20):
                res=f.solve(len(G),H,minimum=2,percent=70,limit=0,layers=h,max_free=4)
                assert res['lower']<=D<=res['weight']and res['k']==k
                if h==20:assert res['exact']
                count+=1
                tg+=res['found']>0;dep+=res['relations']>0;miss+=res['free']>0
    with tempfile.TemporaryDirectory()as d:
        path=Path(d)/'input'
        for inp in ['10 10\n1 0 0 1\n','%%MatrixMarket matrix coordinate integer general\n% test\n2 4 6\n1 1 1\n1 3 -3\n1 4 1\n1 4 1\n2 1 -1\n2 4 3\n','%%MatrixMarket matrix coordinate pattern general\n2 4 4\n1 1\n2 4\n2 1\n1 3\n']:
            path.write_text(inp)
            assert f.read_checks(path)==(4,[(0,2),(0,3)])
    print('small',count,'structured',tg,'dependent',dep,'lifts',miss,flush=True)

def scramble(n,rows,seed):
    rng=random.Random(seed)
    P=list(range(n));rng.shuffle(P)
    rows=[[P[j]for j in row]for row in rows]
    rng.shuffle(rows)
    # Invertible row shears plus repeated and empty rows.
    for u in range(len(rows)//8):
        i,j=rng.sample(range(len(rows)),2)
        rows[i]=sorted(set(rows[i])^set(rows[j]))
    return rows+[[],*rows[:5]],P

def suite(table=None):
    prev={row['id']:row for row in csv.DictReader(open('tables/split-cert.csv'))}
    data=[]
    for name,p,B,seed,L in s.examples():
        v=prev[name];n=int(v['n']);w=int(v['d'])
        clean=list(s.checks(p,B,L))
        for mode in ('plain','permuted'):
            H,P=(clean,list(range(n)))if mode=='plain'else scramble(n,clean,seed+919884)
            result=f.solve(n,H)
            assert result['found']==B and result['ranks']=={p-1:B}and not result['residual']
            assert result['weight']==w==result['lower']and result['exact']
            assert {P[int(a)-1]+1 for a in v['witness'].split()}==set(result['support'])
            out=dict(id=name,mode=mode)
            for k in ('n','k','peeled','anchors','found','row_bound','examined','layers_complete','weight','lower'):
                out[k]=result[k]
            data.append(out)
            print(*out.values(),flush=True)
    if table:
        with open(table,'w',newline='')as f0:
            w0=csv.DictWriter(f0,fieldnames=data[0]);w0.writeheader();w0.writerows(data)
    print('All',len(data),'certificates from H verified. PASS')
if __name__=='__main__':
    small()
    if '--small'not in sys.argv:suite(sys.argv[1]if len(sys.argv)>1 else None)

