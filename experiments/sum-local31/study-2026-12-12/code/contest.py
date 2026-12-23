from mixedplan import prepare,mixed,S
from tempplan import option
from launch import make
from pathlib import Path
import json
TRIAL=option(l=50)
CENTER=mixed(c=100)
ORIGINAL=mixed(c=0)
NEUTRAL=mixed(b=0,c=0)
DONLY=mixed(l=300,y=5)
PAIR=mixed(l=150,y=3)
I4="i-4-10-0-0"
I10="i-10-10-1-32"
METHODS=[TRIAL,CENTER,ORIGINAL,NEUTRAL,DONLY,PAIR,I4,I10,S,"degree","race","fifths"]
SHAPES=[(3,6,127),(3,9,97),(4,6,107),(4,8,89),(4,10,83),(5,10,79)]
TYPES=['switched','short','mild','cols','rows','both','tails','strong']
def plan():
    grid=[(J,L,z,t)for J,L,z in SHAPES for t in TYPES]*3
    if not Path("mixnew.json").is_file():names=prepare('mixnew',grid,831671204)
    else:names=[a['id']for a in json.load(open("mixnew.json"))]
    make("mixnew",names,range(61285311,61285314),METHODS,4,12558893)
    public=[a['id']for a in json.load(open("public69.json"))]
    make("public69",public,range(84684107,84684110),METHODS+['rwAuto'],3,84310112)
    far=[(6,9,103),(6,12,79),(5,7,107),(4,7,137)]
    grid=[(J,L,z,t)for J,L,z in far for t in TYPES]
    if not Path("mixfar.json").is_file():names=prepare('mixfar',grid,913511204)
    else:names=[a['id']for a in json.load(open("mixfar.json"))]
    make("mixfar",names,range(71674331,71674334),METHODS,4,84335735)
if __name__=="__main__":plan()
