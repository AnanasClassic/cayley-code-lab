"""Independent test of choosing whole records, including unseen dependence patterns."""
from localcases import case,groups,p,digest,canonical,json,fresh,Path,random
extra=['grid','cycle','three-copy','scattered','nested']
families=groups+extra
def more(fam,n,k,fraction,seed):
    r=random.Random(seed);h=p.random_rows(n,k,r)
    q=min(k-15,round(k*fraction));A=[]
    if fam=='grid':
        for start in range(0,q-8,9):
            for i in range(3):
                A.append([start+3*i+j for j in range(3)])
                A.append([start+i+3*j for j in range(3)])
    if fam=='cycle':
        # Interlaced triples; each parent participates in two.
        for j in range(q):A.append([j,(j+1)%q])
    if fam=='three-copy':
        for j in range(min(q,(494-n+k)//2)):A.extend([[j],[j]])
    if fam=='scattered':
        for j in range(q//2):
            A.append(sorted(r.sample(range(q),r.choice([2,3,4,5,7,9,10,12,15]))))
    if fam=='nested':
        width=2
        while width<=16:
            for j in range(0,q-width+1,width):A.append(list(range(j,j+width)))
            width*=2
    assert A
    for j,u in enumerate(A):h.append((1<<(n+j))|sum(1<<i for i in u))
    t=n+len(A)
    data=p.rawtext(t,p.scramble(t,h,r,True))
    return data,dict(parent=n,added=len(A),constraint_sizes=[len(z)+1 for z in A],fraction=fraction,
                      touched=len(set(sum(A,[]))),inserted=None)
def generate():
    out=[];label='costhold'
    for j,fam in enumerate(families):
        for i in range(16):
            n=336+10*i
            k=round(n*[.36,.41,.47,.53,.58,.635,.55,.44][(i+3*(i//8))%8])
            f=[.20,.34,.50,.66,.80,.43,.70,.55][(3*i+2*(i//8))%8]
            seed=911452310+j*1000+i
            raw,z=(more if fam in extra else case)(fam,n,k,f,seed)
            N,m,d=canonical(raw);assert k==N-m and N<=1024 and 80<=m<=512 and k<=350 and n-k>=90,(j,i,N,m,k)
            name=f'{label}{j:02d}{i:03d}'
            path=Path('inputs',name+'.txt')
            if path.exists():assert path.read_bytes()==raw
            else:path.write_bytes(raw)
            out.append(dict(id=name,stage=label,family=fam,n=N,k=k,r=m,w=-1,params=z,seed=seed,
                     rref=d,rref_sha256=d,sha256=digest(raw),target=None,target_kind='unlabeled'))
    fresh(label,out);Path(label+'.json').write_text(json.dumps(out,indent=2)+'\n')
    print(label,len(out),[(s,min(x[s]for x in out),max(x[s]for x in out))for s in ('n','k','r')])
if __name__=='__main__':generate()
