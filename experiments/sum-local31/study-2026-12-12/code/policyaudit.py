"""Independent word and scheduling checks, replay every update from stored outcomes."""
from policytrain import *
from analysis import write
from prepare import canonical
from functools import lru_cache
seen=collections.Counter();cost=collections.Counter();timed=collections.Counter();owners={}
@lru_cache(maxsize=60000)
def validate(h,x):
    return not any((a&x).bit_count()%2 for a in matrix(h))
def check(raw,batch,code,models,cap):
    owner=raw['owner']
    job=owner['slurm'];assert owners.setdefault(job,owner)==owner
    assert len(set(owner['cpus']))==20
    rows=raw['trials']
    assert len(rows)==len(batch)==len(set(t['cpu']for t in rows))
    for (name,seed),r in zip(batch,rows):
        assert r['cpu']in owner['cpus'] and (r['name'],r['seed'],r['group'])==(name,seed,code)
        n=META[name]['n'];k=META[name]['k'];m=min(256,k//2)
        order=list(models);random.Random(seed^3196821).shuffle(order)
        assert r['order']==order==list(r['trials'])
        for key,z in r['trials'].items():
            b,accepted,calls,adds,queries,quick,_,c1,c2,c4=z['counters'];p,a,w=z['moves']
            assert b>0 and accepted==w<=a<=p
            assert p==128*(b-(b-1)//2048)
            assert calls>=k*(k+1)//2 and adds==b*m*(m-1)//2 and queries==quick==b*(k-m)*(k-m-1)//2
            assert z['wall']>=.97*cap
            assert c1+c2+c4==len(z['ev'])
            last=[0,n+1,0,0]
            for t,wt,word,bases,checks in z['ev']:
                x=int(word,16)
                assert 0<wt==x.bit_count()<last[1]and x.bit_length()<=n
                assert validate(name,x)
                assert last[0]<=t<=z['wall']+.002 and last[2]<=bases<=b and last[3]<checks<=calls
                last=[t,wt,bases,checks]
                seen['words']+=1
            flag=(code.split('-')[0],key[0])
            seen[flag]+=1;cost[flag]+=z['wall'];timed[flag]+=cap
    assert all(len(q['trials'])==len(models)for q in rows)
    # Re-evaluate the scores independently from the event stream.
    values=score(rows,models,cap)
    for model in models:
        for i,t in enumerate([cap,cap*.4]):
            v=statistics.mean(100*min([x[1]for x in r['trials'][model]['ev']if x[0]<=t]+[META[r['name']]['n']+1])/META[r['name']]['n']for r in rows)
            assert v==values[model][i]
    return values
def audit():
    metadata()
    p=json.load(open(ROOT/'plan.json'))
    assert not(set(p['train'])&{s[0]for s in p['valid']})
    for h in p['train']+[v[0]for v in p['valid']]:
        v=META[h]
        assert canonical(Path('inputs',h+'.txt').read_bytes())==(v['n'],v['n']-v['k'],v['rref_sha256'])
    means={k:init(k)for k in p['models']}
    selected={};training=[];worst=0.
    def replayclose(x,y):
        nonlocal worst
        assert x.keys()==y.keys()
        assert all(len(x[s])==len(y[s])for s in x)
        err=max(abs(a-b) for s in x for a,b in zip(x[s],y[s]))
        assert err<1.e-12,err
        worst=max(worst,err)
    def record(i):
        if i in p['checkpoint']:selected.update({f'{k}.{i:02d}':v for k,v in means.items()})
    for i,batch in enumerate(p['batches']):
        record(i);assert len(batch)==20 and set(h for h,s in batch)<=set(p['train'])
        raw=loadz(ROOT/f'train{i:02d}.json.gz')
        replayclose(means,raw['means'])
        replayclose(policy_epochs(i,raw['means']),raw['pop'])
        # libm implementations of Gaussian perturbations differ by a few
        # representable numbers across architectures. Use the actual actions.
        means=raw['means'];pop=raw['pop']
        vals=check(raw,batch,'train-%d'%i,pop,p['budget'])
        means,j=advance(i,means,pop,vals)
        for key,q in j.items():training.append(dict(epoch=i,model=key,first=q[0],primary=q[1][0],secondary=q[1][1],mean=q[2]))
        print('updates verified',i+1,seen['words'],flush=True)
    record(p['epochs'])
    actual=json.load(open(ROOT/'models.json'))
    replayclose(selected,actual)
    print("maximum replay discrepancy",worst)
    selected=actual
    valid=p['valid'];data=[]
    for j in range(0,len(valid),20):
        raw=loadz(ROOT/f'val{j:03d}.json.gz')
        check(raw,valid[j:j+20],'valid',selected,p['eval_budget'])
        data+=raw['trials']
    hist=score(data,selected,p['eval_budget']);results=[]
    best={};budget=[]
    for k in DIMS:
        entries=sorted((v[0],v[1],s)for s,v in hist.items()if s[0]==k)
        for j,(u,v,x)in enumerate(entries):
            results.append(dict(model=k,config=x,epoch=int(x.split('.')[1]),primary=u,secondary=v,rank=j+1,
                                mean_weight=statistics.mean(min(z[1]for z in q['trials'][x]['ev']if z[0]<=p['eval_budget'])for q in data)))
        o=entries[0][-1];best[k]=dict(id=o,params=selected[o])
        for stage in ('train','valid'):
            ind=(stage,k)
            assert seen[ind]==(15360 if stage=='train'else 1820)
            budget.append(dict(model=k,part=stage,runs=seen[ind],budget=timed[ind],elapsed=cost[ind]))
        print('selection',k,*entries[0],round(cost['train',k]+cost['valid',k],2),flush=True)
    dest=Path('tables/poltrain-winners.json');s=json.dumps(best,indent=2)+'\n'
    if dest.exists():assert dest.read_text()==s
    dest.write_text(s)
    write('poltrain-checkpoints',results);write('poltrain-trajectory',training);write('poltrain-cost',budget)
    print('verified',sum(n for k,n in seen.items()if k!='words'),'runs',seen['words'],'words',validate.cache_info(),'owners',sorted(owners))
if __name__=='__main__':audit()
