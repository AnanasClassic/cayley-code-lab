from protectplan import arms as original,policy,make,Path,json,previous,types,locations
def arm(style=1,res=64,cut=16,b=4,t=512,tilt=0,view=1,mode=3):
    return '-'.join(map(str,('f',view,mode,res,b,t,cut,style,tilt+5,previous()['partial'])))
def design():
    d={}
    # 3 x 3 x 3 = 27 configurations for each primary projected search.
    for style in (0,1):
        for r in (48,64,88):
            for cut in (12,16,19):
                for steps in (256,1024,4096):
                    d[f'c{style}-{r}-{cut}-{steps}']=arm(style,r,cut,t=steps)
    for style in (4,5,9,13,3):
        for r in (48,64,88):
            for cut in ((16,)if style==3 else (14,18)):
                d[f'g{style}-{r}-{cut}']=arm(style,r,cut,t=1024)
    for v in (-2,-1,1,2):
        for r in (48,80):
            d[f'h{v}-{r}']=arm(1,r,16,t=1024,tilt=v)
    d.update({k:v for k,v in original().items()if k in ('main','plain','inner','raw')})
    return d
def prep():
    H=json.load(open('protecthold.json'));f='pjoindev'
    a=[x for x in H if x['params']['location']in(7,12,16)
        and (x['params']['config']+types.index(x['params']['block'])+locations.index(x['params']['location']))%3!=2]
    Path(f+'.json').write_text(json.dumps(a,indent=2)+'\n')
    d=design()
    assert len(set(d.values()))==len(d)and len(a)==90
    make(f,[x['id']for x in a],[85132156,85132157],list(d.values()),1.,42630334)
if __name__=="__main__":prep()
