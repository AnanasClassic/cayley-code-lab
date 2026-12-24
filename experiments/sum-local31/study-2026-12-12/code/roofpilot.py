from covergrid import setup
from pathlib import Path
import json
def run():
    hold=json.load(open('xhold.json'))
    major=[r for i,r in enumerate(hold)if (i//24 in {0,1,2,3,4,9} and i%24>=15)or (i//24 in {5,6}and i%24>=6)]
    methods='steady eqblend oldplus oldprice newprice cheap adapt faces linear eqadapt orbbasic orbdual orbslack orbfull fastthree'.split()
    setup('roofdev',major,7.,2,methods,2147483642)
if __name__=='__main__':run()
