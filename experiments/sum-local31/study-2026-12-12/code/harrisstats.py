from harrisplan import design,Path,json
from foldstats import extract,write,load,mean
def audit(H,p,r):
    z,t=extract(p,H,r)
    N,i,j,k,val=next(x[2:]for x in r['counts']['record']if x[:2]==['F','star'])
    N=int(N)
    assert N==(r['counts']['bases']+31)//32
    z.update(singles=int(i)/N,doubles=int(j)/N,triples=int(k)/N)
    assert z['singles']+z['doubles']+z['triples']<=H[z['name']]['n']+.001
    g=z['policy']
    if g.startswith('h'):
        a,b,c=map(int,g[1:].split('_'));z.update(angle=a,free=b,gamma=c)
        assert bool(c)==(float(val)!=0.)
    return z,t
def dev():
    l='harrisdev';p,H,M,S,rows=load(l);D=design();assert set(D.values())==set(M)and len(rows)==36400
    rec=[audit(H,p,x)[0]for x in rows];write(l+'-runs',rec)
    out=[];winners={}
    names=sorted(H)
    by={(v['name'],v['seed'],v['method']):v for v in rec}
    for group in ('all','J3','J4','J5','J67','J47'):
        hs=[h for h in names if group=='all'or(group=='J47'and H[h]['J']>3)or str(H[h]['J'])in group[1:]]
        batch=[]
        for tag,m in D.items():
            r=[by[x,s,m]for x in hs for s in S]
            z=dict(group=group,H=len(hs),tag=tag,model=tag.split('-')[0],method=m,primary=mean(100*x['wall']/x['n']for x in r),
                early=mean(100*x['early']/x['n']for x in r),wt=mean(x['wall']for x in r))
            z.update({k:mean(x[k]for x in r)for k in ('bases_s','accepted','active','legality','checks_s','hits','thin','singles','doubles','triples')})
            batch.append(z)
        batch.sort(key=lambda x:(x['primary'],x['early'],x['method']))
        out.extend(batch)
        w=winners[group]={}
        for c in ('c0','c35','c70','c100','corr','log','all','stars'):
            a=next(x for x in batch if x['model']==c or c=='all'or c=='stars'and x['model']in ('c35','c70','c100'))
            w[c]=a['method']
            print(group,c,a['tag'],*(round(a[q],5)for q in ('primary','wt','early','singles','doubles','accepted','bases_s')))
    write(l+'-rank',out);Path('tables/harrisdev-winners.json').write_text(json.dumps(winners,indent=2)+'\n')
if __name__=='__main__':dev()
