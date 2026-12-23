from blendholdplan import prepare,DENSE,configure,Path,json,make
from bundleplan import methods
from mirrorplan import label
def shape(i):
    n=318+6*i
    return n,round(n*[.36,.41,.47,.54,.595,.64][(i+3*(i//6))%6])
def materialize():
    names=prepare('tablehold',188340158,DENSE,30,shape)
    H=json.load(open('tablehold.json'))
    print([(k,min(x[k]for x in H),max(x[k]for x in H))for k in ('n','k','r')])
    assert len(names)==300 and min(x['r']for x in H)>=88
def catalog(s):
    return json.load(open('tables/'+s+'dev-winners.json'))
def parts():
    D=catalog('duo');V=catalog('braid')['all'];A=catalog('aid')
    p=D['P']['2'];a=A['23']['4'];v=V['1']
    assert v.startswith('v-1-')and p.startswith('j-2-') and a.startswith('a-2-3-')
    r={'contiguous':D['A']['0'],'parity':p,'independent':D['I']['2'],'same':D['D']['2'],
       'copy':'j-1'+p[3:],'apart':'j-3'+p[3:],'one-bit':'j-4'+p[3:],'one-table':'j-0'+p[3:],
       'bridge':v,'separate':V['0'],'stars':'v-3'+v[3:],'plain-edges':'v-0-0'+v[v.index('-',4):],
       'guided':a,'noguide':'a-1-0'+a[5:],'dynamic':'a-3-3'+a[5:],'anti':'a-4-3'+a[5:],'static':'a-0-0'+a[5:]}
    for k in ('D','B','V','G'):r['ref-'+k]=methods()[k]
    return r
def choose():
    u=catalog('mirror')
    import csv
    rows=list(csv.DictReader(open('tables/mirrordev-rank.csv')))
    best={a:next(v for v in rows if v['kernel']==a)for a in u}
    assert all(best[v]['method']==u[v]for v in u)
    return {name:min((best[a]for a in v),key=lambda t:(float(t['primary']),float(t['early']),t['tag']))['method']for name,v in
            {'single':['one','cheap'],'double':['all','short','two'],'paid':['one','cheap','all','short','two'],'matched':['base']}.items()}
def arms():
    a=parts();a.update(choose())
    for tag in ('single','double'):
        m=a[tag];v=m.split('-')
        def change(i,d):
            b=v.copy();b[i]=str(d);return '-'.join(b)
        a[tag+'-low']=change(2,0)
        a[tag+'-uniform']=label('b-'+'-'.join(v[5:]))
        a[tag+'-blend']='b-'+'-'.join(v[5:])
    m=a['paid'];v=m.split('-');h=a['matched'].split('-')
    a['matched-plus']='-'.join(v[:5]+h[5:])
    a['matched-native']='b-'+'-'.join(h[5:])
    a['fresh']=configure_m(m,keep=0)
    a['fresh-low']=configure_m(m,use=0,keep=0)
    a['alt-margin']=catalog('mirror')['one']
    a['ref-D-plus']='-'.join(v[:5]+a['ref-D'].split('-')[1:])
    a['ref-D-uniform']=label(a['ref-D'])
    a['ref-D-low']=configure_m(a['ref-D-plus'],use=0)
    for k in ('paid','matched','single','double'):
        a['scalar-'+k]='z'+a[k][1:]
    return a
def configure_m(m,**kv):
    h=m.split('-')
    for k,u in kv.items():h[{'keep':11,'use':2}[k]]=str(u)
    return '-'.join(h)
def freeze():
    names=[v['id']for v in json.load(open('tablehold.json'))]
    a=arms();print(choose(),a)
    m=list(dict.fromkeys(a.values()));print(len(m),len(m)*900)
    make('tablehold',names,[74563216,74563217,74563218],m,4,97415609)
if __name__=="__main__":
    if not Path('tablehold.json').exists():materialize()
    if Path('tables/mirrordev-winners.json').exists():freeze()
