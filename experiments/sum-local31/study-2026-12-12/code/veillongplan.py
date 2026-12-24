from horizons import reproduce
from suiteplan import *
def arms():
    neutral="hit-zero-8-2-3-18-100-64-256-2048-135"
    return dict(guide=suite(61,32,12,65),omit=suite(45,32,12,65),
                hidden=suite(53,32,12,65,local="none"),neutral=suite(53,32,12,65,walk=neutral,local="none"))
if __name__=="__main__":reproduce("veillong","veilhold",arms(),120,591473716)
