from foldplan import name,make,json,Path
def trial(s,angle=45,tilt=0,proposals=128,tune=100,mode='hit'):
    return name(f'h{angle}_{tilt}_{s}',8,2,3,18,64,proposals,2048,tune,mode=mode)
def grid():
    return ((64,100),(128,65),(128,100),(128,175),(128,300),(128,520),(256,135))
def design():
    d={}
    for s in (0,35,70,100):
        for angle in (30,45,68):
            for tilt in (0,4):
                for steps,tune in grid():
                    d[f'c{s}-{angle}-{tilt}-{steps}-{tune}']=trial(s,angle,tilt,steps,tune)
    for key in ('log','corr'):
        for steps,tune in grid():
            d[f'{key}-{steps}-{tune}']=name(key,8,2,3,18,64,steps,2048,tune)
    return d
def dev():
    cases=json.load(open("folddev.json"))
    D=design();assert len(set(D.values()))==len(D)
    label="harrisdev";Path(label+'.json').write_text(json.dumps(cases,indent=2)+'\n')
    print(len(cases),len(D))
    make(label,[x['id']for x in cases],[112413891,112413892],list(D.values()),.76,83474470,rounds=0)
if __name__=="__main__":dev()
