from harrisplan import grid,trial,Path,json,make
def tangent(plane,angle=68,tilt=4,steps=256,tune=135):
    return trial(70,angle,tilt,steps,tune).replace('_70-',f'_70_{plane}-')
def design():
    d={}
    for plane in (0,1,2,3,4):
        for angle in (30,45,68):
            for tilt in (2,4):
                for steps,tune in grid():
                    d[f'q{plane}-{angle}-{tilt}-{steps}-{tune}']=tangent(plane,angle,tilt,steps,tune)
    return d
def dev():
    cases=json.load(open("harrisdev.json"));D=design();assert len(set(D.values()))==len(D)==210
    label="tangentdev";Path(label+'.json').write_text(json.dumps(cases,indent=2)+'\n')
    print(len(cases),len(D))
    make(label,[x['id']for x in cases],[112413891,112413892],list(D.values()),.76,83474470,rounds=0)
if __name__=="__main__":dev()
