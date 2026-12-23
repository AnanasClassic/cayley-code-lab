from commonspec import *
if __name__=="__main__":
    H=inputs("common48");a=algorithms()
    ms=['local','support','part','rw0','rwAuto','QDistEvol','QDistRndMW','BP-OSD','Sisyphus']
    schedule("swift48",H,{m:a[m] for m in ms},15,[728495,728496],2,276802)

