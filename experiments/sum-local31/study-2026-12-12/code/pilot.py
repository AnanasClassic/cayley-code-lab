from launch import make,META
def names(stage):return [k for k,m in META.items() if m['stage']==stage]
def pilot():
    cand=['sum-0-15-4','sa-0-15-4','mlp-0-15-4','stern12']
    for z in ('sa','sb','sc','sd'):
        for tau in [13,15]:
            for ext in [0,1]:
                if (z,tau,ext)==('sa',15,0):continue
                cand.append(f'{z}-0-{tau}-4-50-{ext}')
    cand+=['sd-12-13-4-50-1','sd-13-13-4-50-1','sc-12-13-4-50-1','sc-0-14-1-45-1','sd-0-14-1-43-1','sd-0-14-8-55-1','sd-0-14-4-59-1','sd-0-14-4-40-1','sd-0-12-4-50-0','z_sd-0-13-4-50-1']
    make('p1',names('dev'),range(5122100,5122103),cand,1.5,9951)
    make('stream',[k for k in names("dev") if META[k]['k']<=256],range(5122100,5122103),
        ['st-12-15-4','st-13-15-4','st-14-15-4','st-15-15-4','st-14-13-4','st-14-15-1','sa-0-15-4'],1.5,9952)
if __name__=="__main__":pilot()
