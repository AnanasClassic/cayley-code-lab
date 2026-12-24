from localplan import methods,label,design,Path,json,make
from bundleplan import label as repeated
def winners():
    w=json.load(open('tables/localdev-winners.json'))['all']
    return {t:w[key]for t,key in [('vanilla','plain'),('short-best','row0'),('partial','row50'),('full-best','row100'),('quarter-best','row25')]}
def arms():
    a=winners();K=methods()
    assert a['partial']==label(K['D'],1,50) and a['vanilla']==label(K['B'],0)
    for t,m in K.items():
        a['plain-'+t]=label(m,0);a['half-'+t]=label(m,1,50)
    for tag,d,u,c in [('all',1,100,100),('all-random',3,100,100),('all-mixed',2,100,100),('random',3,50,100),('mixed',2,50,100),
                         ('short',1,0,100),('short-cap',1,0,50),('half-cap',1,50,50),('quarter',1,25,100),('three',1,75,100)]:
        a[tag]=label(K['D'],d,u,c)
    a['pairs']=repeated(K['V'],2,100)
    a['limited']=label(K['D'],1,50,w=4)
    for key in ('partial','short-best','random','vanilla','all','plain-D'):
        a['scalar-'+key]='z'+a[key][1:]
    return a
def freeze():
    names=[v['id']for v in json.load(open('localhold.json'))]
    a=arms();print(winners(),a)
    m=list(dict.fromkeys(a.values()));print(len(m),len(m)*702)
    make('localhold',names,[25337901,25337902,25337903],m,3,76246932)
if __name__=="__main__":freeze()
