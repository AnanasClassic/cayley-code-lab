from commonspec import *
METHODS=['local','support','part','SUM','MLP','rw0','rw5','rwAuto','QDistEvol','QDistRndMW','BP-OSD','Sisyphus']
if __name__=="__main__":
    H=inputs('sealed')
    assert len(H)==96 and Counter(x['block']for x in H)=={'familiar':64,'different':32}
    a=algorithms();assert len(METHODS)==12
    schedule('sealed',H,{m:a[m]for m in METHODS},1800,[93849327,93849328],2,69980545)
