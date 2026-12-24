"""Second exact panel with recent external implementations."""
from cert48plan import panel,inputs,json
from modern import PROOFS
if __name__=="__main__":
    d={'local':json.load(open('results/common48/plan.json'))['methods']['local'],'peel':'peel'}
    d.update({m:m for m in PROOFS})
    panel(inputs('common48'),d,120.,81000188,624038790,'modern48','common48')
