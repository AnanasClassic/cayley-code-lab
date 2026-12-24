from foldplan import name,make,json,Path
def close(m,**opts):
    v=m.split('-')
    assert len(v)==11
    for k,t in opts.items():
        v['mode policy probes observe pad tau ratio bits attempts rr beta'.split().index(k)]=str(t)
    return '-'.join(v)
def arms():
    tab=json.load(open('tables/folddev-winners.json'))
    main=tab['all']['best']
    assert main==name('log',8,2,3,18)
    A=dict(active=main,aligned=close(main,observe=1),ordinary=close(main,observe=0),unpad=close(main,pad=0),
           top=close(main,mode='top'),unranked=close(main,mode='top',observe=1),
           sample4=close(main,observe=3),sample16=close(main,observe=4),
           activeCorr=close(main,policy='corr'),
           log='hit-log',corr='hit-corr',imp='i-4-10-0-0',bestDirect=tab['all']['direct'],bestFixed=tab['all']['fixed'])
    for j in ('3','4','5','67'):
        z=tab['J'+j];A['pick'+j]=z['best']
        A['baseline'+j]=z['fixed']
        A['old'+j]=z['direct']
    A['scalar-active']='z-'+main;A['scalar-aligned']='z-'+A['aligned']
    return A
if __name__=='__main__':
    A=arms();M=list(dict.fromkeys(A.values()));print(len(M),'methods',A)
    make('foldhold',[v['id']for v in json.load(open('foldhold.json'))],[38230232,38230233,38230234],M,4,595836881,rounds=1024)
