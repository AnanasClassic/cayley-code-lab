from pilot import make,names
if __name__=="__main__":
    cand=['sum-0-15-4','sd-0-14-4-50-1','sd-0-14-4-50-0','sd-0-14-4-40-1',
          'sd-0-14-4-45-0','sd-0-14-6-44-0','sd-0-14-3-57-0','sd-0-14-2-50-0',
          'xp-0-14-4-50-1','xp-0-14-4-43-1','sd-0-14-4-47-1-16']
    for version,t in [('xr',14),('xt',13),('xu',13),('xf',13),('xs',8),('xy',8),('xz',8)]:
        for s,e in [(43,0),(50,1)]:
            cand.append(f'{version}-0-{t}-4-{s}-{e}')
    make('p2',names('tune'),range(5134900,5134903),cand,2.,709891)
