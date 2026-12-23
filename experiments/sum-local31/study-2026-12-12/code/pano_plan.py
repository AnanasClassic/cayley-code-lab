from panorama import *
PRIMARY=u(s=5,a=1)
METHODS=[PRIMARY,'degree',SD,L,MLP,SUM,'rwAuto','QDistEvol','QDistRndMW',
         u(s=5,a=1,l=0),u(s=5,a=1,struct=0),u(s=2,a=1),
         'race','dilute','choice']
if __name__=='__main__':
    data=json.loads(Path('pano.json').read_text())
    assert len(set(METHODS))==15
    make('pano',[x['id']for x in data],[99253531,99253532,99253533],METHODS,4,782913425)
