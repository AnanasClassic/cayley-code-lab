"""Read-only retrospective sensitivity audit; no search or solver. Python ≥3.11.
Reads only the local release, except --raw (reopen 15 original H, check 135 supports).
"""
from pathlib import Path
from fractions import Fraction as F
from collections import Counter, defaultdict
from itertools import combinations
import hashlib,sys,io,csv,argparse
if not __debug__:sys.exit('Disable -O')
R=Path(__file__).resolve().parents[1]

def read(name):
    with (R/(name+'.csv')).open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def output(name, rows,write):
    s=io.StringIO();w=csv.DictWriter(s, list(rows[0]), lineterminator='\n');w.writeheader();w.writerows(rows)
    t=s.getvalue().encode('utf-8-sig');p=R/'analysis'/(name+'.csv')
    if write:p.write_bytes(t)
    assert p.read_bytes()==t, name

def rank(words):
    # pivots from left to right, integer with the leftmost bit at highest index
    b={}
    for w in words:
        while w:
            j=w.bit_length()
            if j not in b:b[j]=w;break
            w^=b[j]
    return len(b)

def run(raw, write):
    t={a['row']:a for a in read('data/SHAD_671')if a['last_cutoff']=='1'}
    x={a['row']:a for a in read('analysis/next_15')};p={a['parent']:a['row'] for a in x.values()}
    assert len(x)==len(p)==15 and len(t)==611
    witnesses=defaultdict(list); weights={}
    for f in ('upper_witnesses','other_witnesses','external_witnesses'):
        for a in read('data/'+f):
            i=a.get('row',p.get(a.get('parent','')))
            if i not in x:continue
            v=x[i];s=set(map(int,a['support'].split()));w=int(a.get('weight',a.get('external_word')))
            assert a['id']==v['id'] and 0<=float(a['at_time'])<=float(v['seconds'])+1e-8
            assert a.get('input_sha256',a.get('sha256',v['sha256']))==v['sha256']
            assert len(s)==w==len(a['support'].split()) and min(s)>=1 and max(s)<=int(v['n'])
            m=a.get('method','Linear') if f!='external_witnesses' else 'external'
            witnesses[i].append((m,a['seed'],s))
            if m!='external':
                k=(i,m,a['seed']);assert k not in weights;weights[k]=w
    freq=Counter(); counts=Counter(a['parent']for a in t.values());files=defaultdict(list)
    for a in read('data/project_files'):
        if a['role']=='old H':files[a['sha256']].append(a['path'])
    for a in read('data/outcomes'):
        i=a['row']
        if i not in t:continue
        k=(i,a['method'],a['seed']);w=int(a['weight']);u=int(t[i]['d_upper']);assert w>=u
        if i in x:assert weights.pop(k)==w
        if w==u:freq[i,a['method']]+=1
    assert not weights
    deltas={i:freq[i,'Linear']-freq[i,'SUM'] for i in t}
    assert {i for i in t if deltas[i]}==set(x)
    sheets=[];nw=checks=0
    for i,v in x.items():
        z=t[i]; u=int(z['d_upper']);n=int(z['n']);k=int(z['k']);starts=int(v['starts'])
        assert all(z[h]==v[h] for h in ('id','panel','parent','sha256','starts','family','n','k','seconds','weight_multiple'))
        assert (v['proved_lower'],v['proved_upper'])==(z['d_lower'],z['d_upper']) and counts[z['parent']]==1 and not z['d_exact']
        assert [freq[i,m]for m in ('Linear','SUM')]==[int(v[m+'_at_U'])for m in ('Linear','SUM')]
        assert deltas[i]==int(v['difference_if_exact_at_U']) and v['difference_if_strictly_less']=='0'
        path,=files[v['sha256']];curr=witnesses[i];nw+=len(curr)
        assert Counter(m for m,j,s in curr)=={'Linear':starts,'SUM':starts,'Sisyphus':starts,'external':1}
        if raw:
            rawH=(R.parent/path).read_bytes();assert hashlib.sha256(rawH).hexdigest()==v['sha256']
            rows=rawH.splitlines();assert all(len(b)==n and set(b)<={48,49}for b in rows)
            assert n-rank(map(lambda s:int(s,2),rows))==k
            for _,_,s in curr:
                for r in rows:
                    assert sum(r[j-1]-48 for j in s)%2==0
                checks+=len(rows)
        # count distinct supports to distinguish a repeated witness from extra evidence
        eq={tuple(sorted(s))for m,j,s in curr if len(s)==u}
        assert eq and min(len(s)for m,j,s in curr)==u
        sheets.append(dict(row=i,id=v['id'],file_from_project=path,sha256=v['sha256'],checked_words=len(curr),at_U=sum(len(s)==u for m,j,s in curr),distinct_at_U=len(eq),
                           Linear_at_U=freq[i,'Linear'],SUM_at_U=freq[i,'SUM'],other_series_U=int(any(m=='external'and len(s)==u for m,j,s in curr)),
                           L=z['d_lower'],U=u,multiple=z['weight_multiple'],effect_if_equal=deltas[i],effect_if_lower=0))
    assert sum(a['at_U'] for a in sheets)==40 and sum(a['distinct_at_U'] for a in sheets)==23 and sum(a['distinct_at_U']==1 for a in sheets)==9
    print(len(sheets),'matrices;',nw,'witnesses;',checks,'raw parity checks' if raw else 'raw checks (table-only mode)')
    neg=tuple(i for i in x if deltas[i]<0);pos=tuple(i for i in x if deltas[i]>0)
    assert len(neg)==13 and len(pos)==2
    ref=[a for a in read('analysis/weighted_hit_bounds')if a['scope']=='longest' and (a['first'],a['second'])==('Linear','SUM')];assert len(ref)==8
    study=[];cols={}; goodsets=[]; tickets=[]
    for item in ref:
        name=item['unit'];size=int(item['n'])
        if name=='cutoff':
            assert size==sum(int(h['starts'])for h in t.values())
            b={i:F(deltas[i],size)for i in x}
        else:
            cluster={i:(a['n'],a['k']) if name=='nk' else a[name]for i,a in t.items()};ct=Counter(cluster.values());assert len(ct)==size
            b={i:F(deltas[i],int(t[i]['starts'])*size*ct[cluster[i]])for i in x}
        assert sum(1 for v in b.values()if v)==int(item['groups_matter'])
        lo=sum(b[i] for i in neg);hi=sum(b[i] for i in pos)
        assert float(lo*100)==float(item['low_pp'])and float(hi*100)==float(item['high_pp'])
        # Enough U-equalities on the negative side for a strictly negative result,
        # even if both positive terms are realized and all other contributions are 0.
        ss=sorted((b[i] for i in neg));any_n=next(j for j in range(1,len(ss)+1)if sum(ss[-j:])+hi<0)
        min_n=next(j for j in range(1,len(ss)+1)if sum(ss[:j])+hi<0)
        N=sum(1 for a in combinations(neg,3)if hi+sum(b[i]for i in a)<0)
        val=dict(unit=name,n=size,low_exact=str(lo),high_exact=str(hi),smallest_sufficient_count=min_n,any_sufficient_count=any_n,sufficient_triples=N,all_triples=286)
        print(val);study.append(val);cols[name]=b
    for a in combinations(neg,3):
        if all(sum(b[i]for i in a+pos)<0 for b in cols.values()):goodsets.append(a)
    print('triples sufficient at once:',len(goodsets),'of 286')
    exceptions=set(combinations(neg,3))-set(goodsets)
    assert len(exceptions)==10 and all(all(t[i]['panel']=='v1/common48' for i in a)for a in exceptions)
    assert all(sum(cols['panel'][i] for i in a+pos)>0 for a in exceptions)
    assert all(int(v['any_sufficient_count'])<=4 for v in study)
    assert sum(a['checked_words']for a in sheets)==135 and (not raw or checks==59887)
    for a in sheets:
        i=a['row'];tickets.append(dict(row=i,**{'weight_'+u:str(b[i])for u,b in cols.items()}))
    output('day_sheet',sheets,write);output('day_weights',tickets,write);output('day_sensitivity',study,write)
if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('--raw',action='store_true');ap.add_argument('--write',action='store_true');a=ap.parse_args()
    if a.write and not a.raw:ap.error('--write requires --raw')
    run(a.raw,a.write)
