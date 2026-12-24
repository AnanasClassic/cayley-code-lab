"""Read-only integrity and arithmetic check on the supplied tables (stdlib, Python 3.11+).
This deliberately does not import the generating or reduction modules. Run the separate
certificate check (reproduce.py quick) and the raw archival replay for stronger claims.
"""
from pathlib import Path
from collections import Counter, defaultdict
from fractions import Fraction as Q
from itertools import combinations
from statistics import mean
from zipfile import ZipFile
import csv, json, hashlib, sys, re, math, unicodedata
from urllib.parse import unquote
if not __debug__ or sys.version_info < (3, 11):
    sys.exit('Python 3.11+ without -O required')
R=Path(__file__).resolve().parents[1]

def sha(x):
    with (R/x).open('rb') as f: return hashlib.file_digest(f,'sha256').hexdigest()

def tab(name):
    p=R/(name+'.csv')
    with p.open(encoding='utf-8-sig', newline='') as f:
        t=csv.DictReader(f); rows=list(t)
        assert len(t.fieldnames)==len(set(t.fieldnames)) and rows and not any(None in a or None in a.values() for a in rows),name
        return rows

def js(name):return json.loads((R/'verification'/(name+'.json')).read_bytes())
def pair(a):return int(a['n']),int(a['k'])
def pairs(seq):return {pair(a) for a in seq}
def column(seq,k):return {a[k] for a in seq}
def idx(table,k='row'):
    data=tab(table); d={t[k]:t for t in data};assert len(d)==len(data),table
    return d

def main():
    E=idx('data/evidence_status');F=idx('data/final_intervals');B=idx('data/benchmark')
    assert E.keys()==F.keys()==B.keys()==set(map(str,range(1,672)))
    population=list(E.values()); target=Counter(map(pair,population)); G=Counter((a['panel'],pair(a)) for a in population)
    assert len(target)==275 and len(G)==285
    assert [len(column(population,j))for j in ('panel','n','family','id','sha256','space','parent')]==[7,161,52,611,603,541,479]
    assert len({(t['sha256'],t['parent']) for t in population})==603
    assert Counter(t['grade'] for t in population)=={'A2':56,'B1':168,'C1':447}
    controls={pair(t):int(t['d'])for t in tab('data/controls')};assert controls.keys()==target.keys()
    same={}; supports=defaultdict(list); changed=set(); bounds={}
    for i,t in E.items():
        n,k=pair(t);u=F[i];p=t['parent'];b=B[i]
        assert t['sha256']==b['input_sha256'] and t['space']==b['space_hash'] and pair(t)==pair(b)
        assert all(t[x]==u[x]for x in u.keys() & t.keys()),i
        l,h,q=map(int,(u['proved_lower'],u['proved_upper'],u['weight_multiple']))
        assert 1<=l<=h<=n-k+1 and l%q==h%q==0
        assert (l==h)==bool(u['exact'])==(t['grade']=='A2')
        assert (t['grade']!='C1')==bool(t['label'])
        if t['exact']:assert l==int(t['exact'])==int(t['label'])!=controls[n,k]
        if t['source_claim']:assert l<=int(t['source_claim'])<=h
        assert controls[n,k]==int(t['control_d'])
        if l>int(u['base_lower']):changed.add(i)
        assert same.setdefault(p,(n,k,l,h,q))==(n,k,l,h,q),p
        bounds[i]=range(l,h+1,q)
    a=[t for t in population if t['exact']];assert len(pairs(a))==34 and [len(column(a,k)) for k in ('panel','family','sha256','space','parent')]==[2,10,56,56,56]
    assert (len(changed),len({E[i]['parent']for i in changed}))==(15,9)
    with ZipFile(R/'data/original_exact.zip')as z:
        certificates=json.loads(z.read('certificates.json'));assert z.testzip() is None
        assert {(r['id'],*pair(r),int(r['d']),r['input_sha256']) for r in certificates}=={(r['id'],*pair(r),int(r['exact']),r['sha256']) for r in a}
    assert len(pairs(t for t in population if t['label']))==62
    assert len(idx('analysis/structural_tests'))==671 and all(x['not_equivalent']=='1' for x in tab('analysis/structural_tests'))
    print('Frame: 671 rows; 285 panel-pairs; 275 pairs; A2/B1/C1=56/168/447. 56 matched certificates.')
    C=tab('data/catalog_final');assert Counter(r['role']for r in C)=={'word only':10,'Magma completed':130,'Hernando':10}
    assert Counter(r['final']for r in C)=={'A2':38,'B1':102,'C1':10}; CP=pairs(t for t in C if t['role']!='word only')
    D1=tab('data/duplichan_v102_crosswalk');assert [sum(int(a['n'])<=253 if b==0 else int(a['n'])==b for a in D1)for b in (0,255,257,263)]==[19756,19250,3,1]
    assert len(D1)==39010 and [a['row102']for a in D1 if not a['row20dec']]==['39008']
    v=js('multiplier257');g=int(v['old_octal'],8);f=int(v['new_octal'],8)
    assert g==int(D1[v['row']-1]['octal'],8) and v['multiplier']==3 and v['n']==257
    h=sum(1<<((3*j)%257)for j in range(257) if (g>>j)&1)
    while h.bit_length()>=f.bit_length():h^=f<<(h.bit_length()-f.bit_length())
    assert h==0
    D2=tab('data/strict_database');S=[z for z in D2 if int(z['verified'])]
    assert all(int(z['total'])==int(z['verified'])+int(z['other'])for z in D2)
    assert (sum(int(z['total'])for z in D2),len(D2),len(pairs(D2)))==(15019032,57451,15107)
    mask=(R/'data/strict_mask.bin').read_bytes(); assert sha('data/strict_mask.bin')==js('layer_2')['mask_sha256']
    assert len(S)==21697 and int.from_bytes(mask,'little').bit_count()==sum(int(z['verified'])for z in S)==1743274
    assert sum(int(z['verified'])for z in S if int(z['d'])*10<int(z['n']))==1722747
    assert sum(10*min(b)<int(E[i]['n'])for i,b in bounds.items())==575
    assert sum(10*max(b)<int(E[i]['n'])for i,b in bounds.items())==101
    gap=100*(Q(1722747,1743274)-Q(575,671));assert 13.12<gap<13.13
    assert len(tab('data/guava_logs'))==2000 and sum(int(z['timeout'])for z in tab('data/guava_logs'))==43
    D1P,D2P,SP=map(pairs,(D1,D2,S));assert D1P<=D2P
    new=tab('data/construction_bounds');a,b=({pair(t):int(t['published_bound'])for t in new if t['release']==q}for q in ('102','114'))
    assert len(a)==666 and len(b)==778 and set(a)<set(b) and [(p,a[p],b[p])for p in a if a[p]!=b[p]]==[((240,56),63,64)]
    graph=[t for t in tab('data/construction_graph')if t['release']=='114'];roots=Counter(t['root']for t in graph if t['final']=='1');assert (len(graph),len(roots),sum(roots.values()),max(roots.values()))==(960,95,778,159)
    print('Duplichan: 39,010 and 15,019,032. Layer S: 1,743,274. delta<0.1 gap >= %.6f pp (unrounded bound; display truncated).'%(int(1e6*gap)/1e6))
    # Reverse match the requested products, not a Cartesian product of catalogues.
    def tensor(A):
        return {(n,k) for n,k in target if any(1<a<n and n%a==k%b==0 and (n//a,k//b) in A for a,b in A)}
    wide={(n,k)for n,k in target if any(n%a==0 and k%b==0 and k//b<=n//a for a in range(2,n)for b in range(1,min(k,a)+1))}
    assert len(wide)==226
    cases={'limit_arithmetic':wide}
    for word,cells in [('C',CP),('D102',D1P),('D20',D2P),('CD102',CP|D1P),('CD20',CP|D2P),('S',SP)]:
        hits=tensor(cells);cases[word+'_tensor']=hits;cases[word+'_direct']=cells & target.keys();cases[word+'_tensor_direct']=cases[word+'_direct']|hits
    cases['S_sum']={(n,k)for n,k in target if any((n-u,k-v)in SP for u,v in SP)}
    cases['S_plotkin']={(n,k)for n,k in target if n%2==0 and any((n//2,j)in SP and (n//2,k-j)in SP for j in range(1,k))}
    cases['S_four']=cases['S_sum']|cases['S_plotkin']|cases['S_tensor']|cases['S_direct']
    cov=idx('analysis/coverage','scenario'); rows=tab('analysis/coverage_by_pair')
    for scenario,hits in cases.items():
        assert hits==pairs(t for t in rows if t[scenario]=='1')
        assert [len(hits),sum(y in hits for _,y in G),sum(target[y]for y in hits)]==[int(cov[scenario][u]) for u in ('exact_nk','exact_panel_nk','rows_at_nk')],scenario
    assert [len(cases[name])for name in 'C_tensor D102_tensor CD102_tensor CD102_tensor_direct CD20_tensor_direct S_direct S_tensor S_sum S_plotkin S_four'.split()]==[1,4,22,55,149,0,98,150,45,205]
    tx=idx('analysis/tensor_final');assert tx.keys()=={i for i in E if pair(E[i]) in cases['S_tensor']} and all(z['tensor_ruled_out']=='1'for z in tx.values())
    px=idx('analysis/plotkin_exclusions');assert px.keys()=={i for i in E if pair(E[i]) in cases['S_plotkin']} and len(px)==57
    assert sum(js('cyclic_blind')['conditions'].values())==671 and not js('cyclic_blind')['cannot_exclude_full']
    print('Parameter matches: 1/4/22/55 -> 149. S direct/tensor/sum/Plotkin/union=0/98/150/45/205.')
    outcomes=tab('data/outcomes');assert len(outcomes)==6723
    witnesses={}
    for r in tab('data/upper_witnesses')+tab('data/other_witnesses'):
        i=r['row'];key=(i,r['seed'],r.get('method','Linear'));u=E[i];w=int(r['weight']);support=set(map(int,r['support'].split()))
        assert key not in witnesses and len(support)==w and min(support)>=1 and max(support)<=int(u['n']) and r['id']==u['id']
        assert float(r['at_time'])<=float(u['seconds'])+1e-8
        witnesses[key]=w
    stats=defaultdict(Counter);results=defaultdict(Counter);byrow=defaultdict(Counter);M=['Linear','SUM','Sisyphus']
    for r in outcomes:
        i,m=r['row'],r['method'];w=int(r['weight']);u=E[i];d=bounds[i]
        assert w==witnesses.pop((i,r['seed'],m)) and w>=max(d) and w%d.step==0
        y='no' if w>max(d)else 'yes'if len(d)==1 else 'unknown';assert y==r['outcome']
        results[i,m][y]+=1;stats[i,m][w]+=1;byrow[i][m]+=w
    assert not witnesses
    for i,v in E.items():
        for m in M:
            assert sum(stats[i,m].values())==int(v['starts']) and abs(byrow[i][m]/int(v['starts'])-float(v[m+'_mean']))<1e-10
    assert Counter(E[i]['grade']for i,z in byrow.items() if z['SUM']!=z['Linear'])=={'C1':99}
    latest={v['id']:i for i,v in sorted(E.items(),key=lambda z:float(z[1]['seconds']))}
    for scope,ids in [('all_cutoffs',list(E)),('longest',list(latest.values()))]:
        grp=defaultdict(list)
        for i in ids:grp[E[i]['parent']].append(i)
        for t in tab('analysis/impact_summary'):
            if t['sources']=='all' and t['scope']==scope:
                for y in ['yes','no','unknown']:assert int(t[y])==sum(results[i,t['method']][y]for i in ids)
        for m1,m2 in combinations(M,2):
            c={p:[sum(stats[i,m1][d]-stats[i,m2][d]for i in ii) for d in bounds[ii[0]]] for p,ii in grp.items()}
            low=sum(map(min,c.values()));high=sum(map(max,c.values()));rel={p:x for p,x in c.items() if len(set(x))>1}
            t,=[t for t in tab('analysis/impact_differences') if (t['sources'],t['scope'],t['method_1'],t['method_2'])==('all',scope,m1,m2)]
            assert (low,high,len(rel))==tuple(int(t[u]) for u in ('low','high','affecting'))
            if m1=='Linear' and m2=='SUM':
                change=mean(mean(Q(byrow[i][m1]-byrow[i][m2],int(E[i]['starts']))for i in ids_) for ids_ in grp.values())
                print(f'{scope}: {len(ids)} rows; {sum(int(E[i]["starts"])for i in ids)} per method; Linear-SUM true hits in [{low},{high}], {len(rel)} groups; parent mean {float(change):+.9f} bits.')
                if scope=='longest':
                    q=idx('analysis/next_15','parent');assert len(q)==15 and q.keys()==rel.keys() and set(q).isdisjoint(E[i]['parent']for i in changed)
                    assert all(int(q[p]['difference_if_exact_at_U'])==v[-1] and set(v[:-1])=={0} for p,v in rel.items())
                    assert round(float(change),3)==.147 and (low,high)==(-13,2)
    for v in js('print_check'):assert sha(v['file'])==v['sha256']
    for mode,c in [('quick',8),('tables',82),('full',160)]:
        items=idx('verification/replay_'+mode,'path');assert len(items)==c
        for f,r in items.items():assert r['comparison']=='same_bytes' and sha(f)==r['sha256'],f
    print('PDF checksums and all archived comparison hashes OK.')
    if (R/'SHA256SUMS.txt').exists():
        lines=(R/'SHA256SUMS.txt').read_text(encoding='utf8').splitlines()
        for ln in lines:
            digest,n=ln.split('  ',1);assert sha(n)==digest,n
        print(f'Package manifest: {len(lines)} files OK.')
    refs=0
    for x in [*R.glob('*.md'),*R.glob('[!.]*/*.md')]:
        for link in re.findall(r'\[[^\]\n]+\]\(([^)\n]+)\)',x.read_text(encoding='utf8')):
            if ':' in link or link.startswith('#'):continue
            p=(x.parent/unquote(link.split('#')[0])).resolve()
            assert p.exists() and p.is_relative_to(R),(x,link)
            refs+=1
    print('Local Markdown paths:',refs,'OK. See verification/reproducibility.md for stronger checks.')
if __name__=='__main__':main()
