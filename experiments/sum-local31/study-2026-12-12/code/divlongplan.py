from diverseplan import arms,subset
from horizons import reproduce
def longarms():
    a=arms()
    return {k:a[k]for k in ('part','whole','regular','samewhole','prior','degree','rwAuto')}
if __name__=="__main__":
    A=longarms()
    unique={k:v for i,(k,v)in enumerate(A.items())if v not in list(A.values())[:i]}
    reproduce("divlong","diverse",unique,120.,149594398,source_ids=subset())
