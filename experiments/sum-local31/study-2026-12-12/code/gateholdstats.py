from gatestats import *
from pathlib import Path
import math
def holm(rows):
    v=0
    for i,r in enumerate(sorted(rows,key=lambda h:h['p'])):
        v=max(v,min(1.,(len(rows)-i)*r['p']))
        r['holm']=v
    return rows
def primary(label,pairs):
    data=[]
    for r in csv.DictReader(open('tables/'+label+'-comparisons.csv')):
        if r['group']=='all'and (r['method'],r['control'])in pairs:
            r['p']=float(r['p']);data.append(r)
    assert len(data)==len(pairs)
    write(label+'-primary',holm(data))
    for z in data:print('confirm',*(z[k]for k in('method','control')),*[round(float(z[k]),6)for k in ('seconds','control_s','delta','lo','hi','geo','p','holm')],*(z[k]for k in('W','T','L','solved','control_solved')))
def main():
    label='gatehold'
    rows=verify(label,gateaudit,gatemac)
    assert len(rows)==19584
    P=[('overFull',a)for a in ('overPrefix','prefixFree','pair','pairDP','samebases')]
    pairs=P+[('overFull',a)for a in ('steady','overlap','overHist','overGate','pairFull','prefixFull','pairThree','adapt','faces','nostair','A-full-5-3-10')]
    pairs+=[('overGate','overPrefix'),('overHist','overlap'),('overPrefix','prefixFree'),
           ('prefixFull','prefixFree'),('pairFull','pair'),('overHist','pair'),('overPrefix','pair'),('prefixFree','pair'),('pair','pairThree')]
    contrast(label,rows,pairs)
    front(label,rows,[p for p in pairs if not p[1].startswith('A-')]);primary(label,P)
if __name__=="__main__":main()
