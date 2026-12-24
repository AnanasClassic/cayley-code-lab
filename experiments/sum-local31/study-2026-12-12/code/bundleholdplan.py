from bundleplan import methods,label,design,Path,json,make
import csv
def winners():
    rows=list(csv.DictReader(open('tables/bundledev-ranking.csv')))
    assert len(rows)==len(design())
    def first(s):return min((q for q in rows if q["tag"][1]==s),key=lambda q:(float(q['primary']),q['tag']))['tag']
    return first('0'),first('1'),first('2'),first('7')
def arms():
    raw,unique,rich,walk=winners()
    by=design();k=methods()[rich[0]];p=int(rich.split('-')[1])
    v=methods()[walk[0]];j=methods()[unique[0]]
    Z={'global':by[raw],'simple':by[unique],'fit':by[rich],'walk':by[walk],
        'old':label(k),'unique':label(k,1),'raw':label(k,6),'max':label(k,2,100),'random':label(k,3,p),
        'mixed':label(k,4,p),'held':label(k,5,p),'flat':label(v,7,0),'prior':label(j),
        'clean':label(methods()[raw[0]],1),'maxRaw':label(k,4,100),'half':label(k,2,50)}
    for t in ['B','D','V','G']:Z['plain'+t]=label(methods()[t])
    for key in ('fit','unique','mixed','old','global','max'):
        Z['scalar-'+key]='z'+Z[key][1:]
    return Z
def freeze():
    names=[v['id']for v in json.load(open('bundlehold.json'))]
    A=arms();print(winners(),A,flush=True)
    M=list(dict.fromkeys(A.values()));print(len(M),'methods',len(M)*576)
    make('bundlehold',names,[96819331,96819332,96819333],M,3,436170599)
if __name__=="__main__":freeze()
