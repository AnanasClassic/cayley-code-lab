from covergrid import setup
from pathlib import Path
import json
def dev():
    cases=[x for x in json.load(open("xhold.json"))if int(x['id'][-3:])in(13,15,17,18,19,20,21,22,23)]
    methods="overFull pair arc arcPlain arcLoose arcFixed arcShort arcWide arcMix arcTry arcHalf arcBoost".split()
    setup("arcdev",cases,4.,1,methods,22048375)
if __name__=="__main__":dev()
