"""Paired 30-minute extension. Same 192 H, seeds and three 1-file methods."""
from divlongplan import longarms
from horizons import reproduce
def arms():
    a=longarms()
    return {key:a[key]for key in ('part','regular','prior')}
if __name__=="__main__":reproduce("halfhour","divlong",arms(),1800.,133442741)
