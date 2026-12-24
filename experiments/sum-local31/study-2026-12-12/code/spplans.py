from spdesign import *
ALT='td-60-0-160-0-13-50-2048'
I='i-10-10-1-32'
BASE=[P,C,S,B,ALT,I]
FULL=BASE+['td-50-3-72-0-13-50-2048','ta-75-0-72-0-13-50-2048','td-75-0-72-0-10-50-2048','i-4-10-0-0','rw1','rwAuto','QDistEvol','QDistRndMW']
if __name__=="__main__":
    make('spconfirm',names('spconfirm'),range(86123777,86123780),FULL,4,12567960)
    make('spmore',names('spmore'),range(90137118,90137121),BASE,30,12567961)
