from covergrid import setup
from integergen import MODES
from pathlib import Path
import json
def dev():
    cases=json.load(open("results/arcdev/plan.json"))['cases']
    methods=['overFull','arc']+MODES
    setup("intdev",cases,5.,1,methods,602125467)
if __name__=="__main__":dev()
