"""Verify every projection and parity certificate independently using Python only."""
import coveraudit as old
from coveraudit import gen,brute,independent_opt,rank,price
import collections,os,sys,functools
plain_parse=old.parse
plain_audit=old.audit
def parse(text):
    parts=[s.split()for s in text.splitlines()]
    result=plain_parse('\n'.join(' '.join(t)for t in parts if t[0]not in ('F','A')))
    pi=-1
    for p in parts:
        if p[0]=='P':
            pi+=1
            q=result['plans'][pi];q['mult']=[];q['dual']=[]
        if p[0]=='A':
            q['mult'].append(int(p[1]));q['dual'].append(list(map(int,p[2:])))
        if p[0]=='F':
            q.update(kind=p[1],samples=int(p[2]),pool=int(p[3]),proposals=int(p[4]),packs=int(p[5]))
    return result
def audit(info,row,method,truth=None,seconds=1e9):
    # Reuse the independent support/timer checks for rows, while verifying the
    # broader certificate explicitly. The known single-full-set fallback is valid.
    n,h,g,cols=info;k=len(g)
    for p in row['plans']:
        assert len(p['sets'])==len(p['items'])==len(p['mult'])==len(p['dual'])
        cnt=collections.Counter();cost=total=0
        for (s,q),T,U,c in zip(p['items'],p['sets'],p['dual'],p['mult']):
            assert len(T)==s==rank(cols[i-1]for i in T)
            assert all(1<=i<=n for i in T)
            assert 0<q<=s+1 and 0<c<=p['b']
            if U:
                assert set(T)<=set(U)and len(U)==len(set(U))and 1<=min(U)<=max(U)<=n
                x=sum(1<<(i-1)for i in U)
                assert all(not ((x&y).bit_count()&1)for y in g)
                # Equivalent to membership in span(H).
                assert rank([*h,x])==n-k
            cnt.update({j:c for j in (U or T)})
            total+=c*(q+(q%2 if U else 0))
            if method=='bz':q+=k-s;s=k
            cost+=price(k,s,q)
        assert max(cnt.values(),default=0)<=p['b']
        assert total>p['b']*p['w']or p['items']==[[k,k+1]]
        assert p['cost']==cost
    assert sum(p['cost']for p in row['plans'])==row['cost']
    r=dict(row,plans=[],cost=0,status='plan')
    words=plain_audit(info,r,method,None,seconds)
    if row['status'] in ('exact','lower'):
        assert row['covered']==row['plans'][-1]['w'] and row['completed']==row['cost']
        if row['status']=='exact':assert 0<row['d']<=row['covered'] and words
        else:assert row['d']==row['A']==0
        if truth:
            d,x=truth
            if d<=row['covered']:assert row['d']==d and x==words
            else:assert row['status']=='lower'
    else:assert row['status']in ('timeout','plan')
    return words
def quick(M):
    counts=collections.Counter()
    def check(info,row,m,truth=None,seconds=1e9):
        counts.update(p['kind']for p in row['plans'])
        return audit(info,row,m,truth,seconds)
    old.exe=os.environ.get('COVER_EXE','build/layer')
    old.parse=parse;old.audit=check
    old.modes='optimal parity1 parity partition combined'.split()
    old.quick(M)
    print(counts)
if __name__=='__main__':quick(int(sys.argv[1])if len(sys.argv)>1 else 260)
