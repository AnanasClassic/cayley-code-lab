from allocdevplan import arms as design,mode,Path,make,json
def arms():
    d=design();w=json.load(open("tables/allocdev-winners.json"))
    A={key:d[w[key]]for key in sorted(w)}
    _,c,m=w['opt'].split('-')
    for key in ('uniform','original','cal','sorted','proportional','universal','guarded','hard','biased','representative'):
        A['same-'+key]=d[f'{key}-{c}-{m}']
    for key in ['opt','same-original','same-sorted','same-cal']:
        A['scalar-'+key]='z'+A[key][1:]
    return A
if __name__=="__main__":
    d=json.load(open('allochold.json'));a=arms()
    assert len(d)==432 and not {x["rref_sha256"]for x in json.load(open('allocdev.json'))}&{x["rref_sha256"]for x in d}
    A=list(dict.fromkeys(a.values()))
    print(a,len(A),flush=True)
    make('allochold',[h['id']for h in d],[57618121,57618122,57618123],A,2.,49637494)
