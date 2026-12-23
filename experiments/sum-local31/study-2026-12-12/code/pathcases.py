from pathlib import Path
import json,csv,shutil
from spdesign import P,C,S
from launch import make
from prepare import canonical,digest
def main():
    root=Path('inputs')
    small=json.load(open("spdev.json"))
    for v in csv.DictReader(open('tables/cycles.csv')):
        if v['name'] not in ('xu_30','PK_31','xu_42','AJ_52','AJ_58','AJ_95'):continue
        name='beam'+v['name']
        a=Path('qc',v['name']+'.txt').read_bytes()
        n,r,s=canonical(a);assert 64<=r<=512
        (root/(name+'.txt')).write_bytes(a)
        small.append(dict(id=name,stage='beam',family='published',n=n,k=n-r,rows=len(a.splitlines()),target=int(v['d']),target_kind='exact',source=v['name'],J=3,L=5,z=n//5,sha256=digest(a),rref_sha256=s))
    Path('beamcases.json').write_text(json.dumps(small,indent=2)+'\n')
    methods=[f'y-{mode}-128-42-80'for mode in range(6)]+['y-1-768-42-80','y-4-768-42-80',S]
    make('bsp',[v['id']for v in small],range(9197230,9197233),methods+['i-4-10-0-0',P],2,511992)
    make('bdense',[f'val{i:03}'for i in range(10)],range(4113870,4113873),methods,2,511993)
if __name__=="__main__":main()
