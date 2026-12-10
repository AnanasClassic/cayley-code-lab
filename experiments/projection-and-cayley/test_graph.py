from learn import *
import itertools

def test():
    rng=random.Random(741)
    states=[rng.getrandbits(100) for _ in range(50)]
    moves=[rng.getrandbits(100) for _ in range(99)]
    for depth in range(3):
        result=lookup(packed(states),packed(moves),depth)
        for z,(value,i,j) in zip(states,result):
            costs=[z.bit_count()]
            if depth:costs.extend(1+(z^h).bit_count() for h in moves)
            if depth==2:costs.extend(2+(z^h^g).bit_count() for h,g in itertools.combinations(moves,2))
            assert value==min(costs)
            assert value==(z^(moves[i] if i>=0 else 0)^(moves[j] if j>=0 else 0)).bit_count()+int(i>=0)+int(j>=0)
    for name in ['CT_9','CT_16','CT_25','AJ_04']:
        best=999
        for anchor in range(len(basis(name)[2])):
            rec,_=search(name,anchor,'B1',1,16)
            best=min(best,len(rec['events'][-1]['ix']))
        assert best==META[name][1]
    free=free_tensor('QR200','cpu')
    x=free[:3].clone()
    a=torch.tensor([0,2,3])
    for kind in ['raw','context']:
        net=model(kind).eval()
        y=backup(net,kind,x,a,free)
        for i in range(len(x)):
            choices=[float(x[i].sum())]
            for j in range(100):
                if j==a[i]:continue
                child=(x[i]-free[j]).abs()[None,:]
                score=float(predict(net,kind,child,a[i:i+1],free).detach())
                choices.append(1+min(float(child.sum()),max(1.,score)))
            assert abs(float(y[i])-min(choices))<1e-4
    print('B0/B1/B2, certificates, four known distances and both Bellman targets passed')
if __name__=='__main__':test()
