from tileplan import methods,label,design,Path,make,json
from blendholdplan import DENSE
from mergepanel import fresh
from panels import build
import csv
def shape(i):
    n=355+6*i
    return n,round(n*[.34,.40,.48,.54,.595,.64][(i+5*(i//6))%6])
def materialize():
    label='tilehold'
    H=build(label,782141852,DENSE,30,shape,True)
    fresh(label,H)
    for x in H:
        x.update(sha256=x['sha'],rref_sha256=x['rref'],target=None,target_kind='unlabeled',stage=label)
    names=[v['id']for v in H]
    print([(k,min(x[k]for x in H),max(x[k]for x in H))for k in ('n','k','r')])
    assert len(names)==300 and min(x['r']for x in H)>=80 and max(x['r']for x in H)<=512 and max(x['k']for x in H)<=395
    Path('tilehold.json').write_text(json.dumps(H,indent=2)+'\n')
def select():
    x=json.load(open('tables/tiledev-winners.json'))
    rows=list(csv.DictReader(open('tables/tiledev-rank.csv')))
    assert len(rows)==len(design())and {z['method']for z in rows}==set(design().values())
    assert all(next(z['method']for z in rows if z['kernel']==key)==v for key,v in x.items())
    best=next(z['method']for z in rows if z['kernel']in ('two','three','four'))
    allbest=next(z['method']for z in rows if int(z['method'][2])>=2)
    return dict(base=x['base'],one=x['one'],two=x['two'],three=x['three'],four=x['four'],multi=best,selection=allbest)
def changed(m,index,value):
    a=m.split('-');a[index]=str(value);return '-'.join(a)
def arms():
    a=select()
    for tag in ('one','two','three','four','multi','selection'):
        m=a[tag];a[tag+'-off']=changed(m,2,0)
    for tag in ('one','multi','selection'):
        m=a[tag];a[tag+'-top']=changed(m,2,3);a[tag+'-none']=changed(m,2,4)
        a[tag+'-all']=changed(m,2,2)
        a[tag+'-s1']=changed(m,3,1)
        a[tag+'-s4']=changed(m,3,4)
    for tag in ('one','multi','selection','multi-off','base'):a['scalar-'+tag]='z'+a[tag][1:]
    a.update(direct=methods()['D'],near=methods()['B'],mirror=json.load(open('tables/mirrordev-winners.json'))['cheap'])
    return a
def freeze():
    names=[v['id']for v in json.load(open('tilehold.json'))]
    print(select())
    m=list(dict.fromkeys(arms().values()));print(len(m),len(m)*900)
    make('tilehold',names,[61039501,61039502,61039503],m,3,948243645)
if __name__=="__main__":
    if not Path('tilehold.json').exists()or 'sha256'not in json.load(open('tilehold.json'))[0]:materialize()
    if Path('tables/tiledev-winners.json').exists():freeze()
