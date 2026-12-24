from cyclestats import run
from pathlib import Path
import collections,json,gzip
from panostats import write
P=[('cycHist','sysStair'),('cycHist','cycRawHist'),('prefixFree','pair'),('prefixFree','prefixNull')]
A=[('prefixFree','cycHist'),('prefixFree','prefixBare'),('prefixNull','prefixBare'),('prefixBare','orbdual'),('pair','pairnull'),('orbdual','orbbasic'),('orbbasic','adapt'),('prefixFree','adapt'),('cycHist','pair')]
def matched():
    C=collections.defaultdict(collections.Counter)
    root=Path("results/cyclehold")
    meta={a['id']:a for a in json.load(open(root/'plan.json'))['cases']}
    for f in sorted(root.glob('*.json.gz')):
        u=json.load(gzip.open(f));name,seed,_=u['group'];rr=u['records'];fam=meta[name]['family']
        for left,right in P+A+[('cycHist','cycleonly'),('sysStair','sysPlain')]:
            a,b=rr[left],rr[right]
            def path(v):
                return [(w['special'],w['w'],w['b'],w['sets'])for w in v['windows']]
            def count(v):
                return sum(s[10]for w in v['windows']for s in w['steps'])
            pa,pb=path(a),path(b)
            good=all(x['status']=='exact' and x['wall']<=8 for x in (a,b))
            match=good and pa==pb
            x=dict(all=1,warm=int(a['after_probe']==b['after_probe']),first=int(pa[:1]==pb[:1]),both=int(good),full=int(match),
                   eligible=int(match and any(v[0]==5 for v in pa)),eligible_l=int(any(v[0]==5 for v in pa)),
                   eligible_r=int(any(v[0]==5 for v in pb)),eq_tests=int(match and count(a)==count(b)),
                   tests_l=count(a)*int(match),tests_r=count(b)*int(match))
            if left=='cycHist'and right=='cycleonly'and match:assert count(a)==count(b)
            for tag in ('all',fam):C[left,right,tag].update(x)
    out=[dict(left=l,right=r,family=f,**c)for (l,r,f),c in C.items()]
    write('cyclehold-matched',out)
    for x in out:
        if x['family']=='all'and (x['left'],x['right']) in P+[('cycHist','cycleonly')]:print(x)
if __name__=="__main__":run('cyclehold',P,A);matched()
