from horizons import reproduce
from starholdplan import arms as original
def arms():
    a=original()
    return {k:a[k] for k in ('star','off','zero','full')}
if __name__=="__main__":reproduce("starlong","starhold",arms(),120.,976831158)
