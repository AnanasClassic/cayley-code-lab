from covergrid import setup
from pathlib import Path
import json
def dev():
    # Pilot only. Neither input set is new. Use the same shapes per family.
    general=json.load(open('twinhold.json'))
    A=[x for i,x in enumerate(general)if x['family'] not in ('circulant','qc-dense','qc-sparse')and i%24 in (10,12,13,15,16,17,18,19,20,21,22,23)]
    methods='pair pairDP pairThree overlap overlapraw overlapall bandall'.split()
    setup('banddev',A,6.,2,methods,600163614)
    B=[x for i,x in enumerate(json.load(open('orbitrep.json')))if i%2==0]
    methods='pair pairThree orbdual cycleonly cycleplain cyclestrict cyclepair'.split()
    setup('slabdev',B,6.,2,methods,178614135)
    print(len(A),len(B))
if __name__=='__main__':dev()
