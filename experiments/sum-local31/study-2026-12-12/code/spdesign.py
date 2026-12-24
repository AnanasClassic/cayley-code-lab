from regular import stage
from itertools import product
from pathlib import Path
import json,sys
from launch import make
# Six groups, three graphs per length and three lengths. Three independent
# examples per cell on test, one per cell on a disjoint longer repeat.
CONFIG=[(3,6,(71,109,149)),(4,6,(61,89,113)),(4,8,(53,73,97)),(4,10,(47,71,97)),(5,10,(47,73,97)),(3,9,(61,83,107))]
FAMILIES=('QC','layered','switched')
GRID=[(J,L,z,kind)for J,L,lens in CONFIG for z in lens for kind in FAMILIES]
P='td-75-0-72-0-13-50-2048'
C='td-0-0-72-0-13-50-2048'
S='sd-0-14-4-50-0'
B='sa-0-15-4-50-0'
NEG='td-50-3-24-0-13-50-2048'
def inputs():
    stage('spconfirm',GRID*3,515003240)
    stage('spmore',GRID,615022640)
def names(label):
    return [v['id']for v in json.loads(Path(label+'.json').read_text())]
if __name__=="__main__":inputs()
