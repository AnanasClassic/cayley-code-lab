import csv
from twinstats import holm
from analysis import write
from pathlib import Path
import math
def check(label='mergehold'):
    pairs=[('bare-vol','bare-three'),('vol','parity'),('bare-vol','bare-one'),('bare-vol','bare-priced'),('vol','priced'),('vol','unifvol'),('vol','three'),('vol','sweep-faces'),('switch','vol'),('bare-priced','bare-vol')]
    inp=list(csv.DictReader(open('tables/'+label+'-contrast.csv')))
    table={(r['arch'],r['group'],r['primary'],r['control']):r for r in inp}
    p=holm([table['native','all',*v]for v in pairs[:2]])
    write(label+'-primary',p)
    for r in p:print('confirm',r['primary'],r['control'],r['p'],r['holm'])
    for a,b in pairs:
        print(a,b)
        for arch in ['native','scalar']:
            r=table[arch,'all',a,b]
            inf=[round(float(r[x]),4)for x in ['ratio','lo','hi','total_ratio','cpu','records']]
            vals=[round(float(table[arch,q,a,b]['ratio']),4)for q in ('5','6','7','8','other','repeated')]
            print(arch,*inf,r['W'],r['L'],vals)
if __name__=='__main__':check()
