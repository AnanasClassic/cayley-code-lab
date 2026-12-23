from pointdevplan import arms as design,mode,Path,make,json,RULES,previous
def arms():
    d=design();w=json.load(open("tables/pointdev-winners.json"))
    A={key:d[w[key]]for key in sorted(w)}
    _,c,m=w['greedy'].split('-')
    for key in ('ordinary','same','individual','wander','limit','basic','bit','random'):
        A['match-'+key]=d[f'{key}-{c}-{m}']
    for key in ['greedy','match-ordinary','match-same','match-individual']:
        A['scalar-'+key]='z'+A[key][1:]
    A.update(previous())
    A['best-finite']=A[next(t for t in w if t in ('early','middle','late','linear'))]
    return A
if __name__=="__main__":
    d=json.load(open('pointhold.json'));a=arms()
    assert len(d)==384 and not {x["rref_sha256"]for x in json.load(open('pointdev.json'))}&{x["rref_sha256"]for x in d}
    A=list(dict.fromkeys(a.values()))
    print(a,len(A),flush=True)
    make('pointhold',[h['id']for h in d],[33693187,33693188,33693189],A,2.4,16475433)
