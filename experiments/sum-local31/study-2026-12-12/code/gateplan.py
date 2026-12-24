from covergrid import setup
from pathlib import Path
import json
def dev():
    cases=[x for x in json.load(open("rankhold.json"))if int(x['id'][-3:])%3==2]
    cases+=[x for x in json.load(open("cyclehold.json"))if int(x['id'][-3:])%5==1]
    methods="pair pairGate pairFull prefixFree prefixGate prefixFull overlap overHist overPrefix overGate overFull".split()
    setup("gatedev",cases,5.,2,methods,207132702)
if __name__=="__main__":dev()
