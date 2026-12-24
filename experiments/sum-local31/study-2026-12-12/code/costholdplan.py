from costplan import design,methods,label,Path,json,make
from localholdplan import arms as previous
def choose():
    return json.load(open('tables/costdev-winners.json'))['all']
def arms(w=None):
    if w is None:w=choose()
    A={}
    for q,key in ((1,'joined'),(0,'loose')):
        m=w['1-'+str(q)]
        a=[int(t)for t in m.split('-')[1:]]
        assert a[:2]==[q,1] and a[2]in(25,50,75) and a[3]==1
        def at(d,p=a[2],f=1,g=q):return label('b-'+'-'.join(map(str,a[4:])),d,p,g,f)
        A[key]=m
        for t,d in [('rows',0),('cheap',4),('shuffle',2),('reverse',5)]:A[key+'-'+t]=at(d)
        A[key+'-wrong']=at(1,f=0)
        A[key+'-alt']=at(1,g=1-q)
        A[key+'-zero']=at(1,p=0)
        A[key+'-full']=at(1,p=100)
        A[key+'-tuned-row']=w['0-'+str(q)]
        A[key+'-tuned-cheap']=w['4-'+str(q)]
        for t in (key,key+'-rows',key+'-cheap'):A['scalar-'+t]='z'+A[t][1:]
    P=previous()
    for key in ('vanilla','plain-D','partial','short-best','full-best','quarter-best','pairs'):A[key]=P[key]
    return A
def freeze():
    names=[v['id']for v in json.load(open('costhold.json'))]
    a=arms();print(a)
    m=list(dict.fromkeys(a.values()));print(len(m),len(m)*864)
    make('costhold',names,[48601601,48601602,48601603],m,2.5,917325870)
if __name__=="__main__":freeze()
