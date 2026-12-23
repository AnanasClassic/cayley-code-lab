"""Check the frozen per-H replications against both historical sources."""
from pathlib import Path
import json,csv,collections,statistics,sys
from ghaudit import sha,mat,witness
from compareresults import dump
fixed=['QDistEvol','QDistRndMW','GEStim','CCStim','UEStim']
def targets():
    H=json.load(open('ghcheck/benchmarks.json'))
    V={x['id']:x for x in csv.DictReader(open('tables/github-H.csv'))}
    A={}
    for h in H:
        i=h['id'];t=h['reference']or min(x['weight']for x in h['local'].values()if x.get('weight'))
        typ='exact' if h['exact']else 'bound' if h['reference']else 'best'
        assert (V[i]['type'],int(V[i]['target']),V[i]['H_sha256'])==(typ,t,h['H_sha256'])
        A[i]=dict(name=i,n=h['n'],k=h['k'],group=h['group'],typ=typ,target=t,article=int('QDistEvol'in h['paper']),old=int(V[i]['matched']),bp10=int('BP-OSD'in h['local']))
    assert len(A)==171 and sum(x['old']for x in A.values())==67
    assert sum(x['typ']=='exact'for x in A.values())==153 and sum(x['article']and x['typ']=='exact'for x in A.values())==130
    return H,A
def audits(full=False):
    H,A=targets();rows=[];bpfound=0
    for h in H:
        i=h['id'];raw=Path('ghcheck/H',i+'.txt').read_bytes()
        assert sha(raw)==h['H_sha256'];gen=mat(raw,h['n'],h['n']-h['k'])
        for m in fixed+['BP-OSD']:
            path=Path('results/ghext',m+'-'+i+'.json')
            linux=Path('results/bplinux',path.name)
            if m=='BP-OSD' and linux.is_file():path=linux
            if m=='BP-OSD'and not path.exists() and not full:continue
            u=json.load(open(path));ev=u['events'];counts=u['counts']
            assert u['name']==i and u['method']==m and u['seed']==347 and u['H']==h['H_sha256'] and u['seconds']>0
            c=counts['improved_at'] if m=='BP-OSD' else [1]*len(ev)
            if m=='BP-OSD':
                bpfound+=1
                assert len(c)==len(ev) and 1<=min(c)<=max(c)<=10000 and sorted(set(c))==c
            for j,(stamp,w,s)in enumerate(ev):
                witness(h,gen,s,w)
                assert 0<stamp<=u['seconds']and (not j or ev[j-1][0]<=stamp and ev[j-1][1]>w)
            if m not in fixed[2:]:assert counts['trials']==10000 and ev
            cases=[(m,10000 if m not in fixed[2:]else 1)]
            if m=='BP-OSD':cases.insert(0,('BP-100',100))
            for method,limit in cases:
                old=h['local'].get(method,{})
                e=[x for j,x in zip(c,ev)if j<=limit]
                w=e[-1][1] if e else None
                s=sorted(e[-1][2]) if e else []
                equal=(w==old.get('weight')and s==sorted(old.get('support',[])))if old else None
                if m in fixed:
                    assert equal,(i,m,w,s,old)
                    if m in fixed[:2]:assert old['at_returned_weight']==counts['hits_first_epoch']
                assert not w or not h['exact'] or w>=A[i]['target']
                rows.append(dict(**A[i],method=method,limit=limit,old_weight=old.get('weight'),weight=w,matched=int(equal) if old else None,
                                 word=int(w is not None),hit=int(bool(w and w<=A[i]['target'])),old_hit=int(bool(old.get('weight')and old['weight']<=A[i]['target']))if old else None,
                                 improved=int(bool(w and w<A[i]['target'])),seconds=u['seconds']if method!='BP-100'else None))
    groups=[]
    for name,pred in [('all',lambda x:True),('original130',lambda x:x['article']and x['typ']=='exact'),
         ('extra23',lambda x:not x['article']and x['typ']=='exact'),('exact153',lambda x:x['typ']=='exact'),('bounds10',lambda x:x['typ']=='bound'),
         ('open8',lambda x:x['typ']=='best'),('missingBP41',lambda x:not x['bp10'])]:
        for m in fixed+['BP-100','BP-OSD']:
            a=[x for x in rows if x['method']==m and pred(x)]
            if not a:continue
            old=[x for x in a if x['matched']is not None]
            groups.append(dict(stratum=name,method=m,H=len(a),published=len(old),matched=sum(x['matched']for x in old),words=sum(x['word']for x in a),
                oldhits=sum(x['old_hit']for x in old),hits=sum(x['hit']for x in a),better=sum(x['improved']for x in a),
                total_time=sum(x['seconds']for x in a) if m!='BP-100'else None))
            if name in ('all','exact153'):print(name,m,*list(groups[-1].values())[2:-1])
    print('historical fixed-method records with matching word or same absence',sum(r['matched']for r in rows if r['method']in fixed),'BP-OSD',bpfound)
    tag='ghext'+('' if bpfound==171 else '-partial')
    dump('tables/'+tag+'-H.csv',rows)
    dump('tables/'+tag+'-main.csv',groups)
    return rows,groups
if __name__=="__main__":audits('--full'in sys.argv)
