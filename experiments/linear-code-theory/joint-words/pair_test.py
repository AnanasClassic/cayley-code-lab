"""Малая проверка веса пары как признака. Независима от доказательств."""
from random import Random
from math import comb
from statistics import mean,stdev
from finite import span,bits


def overlap(z,x,n):
    # Среднее по равномерному дополнению или прореживанию до n/2.
    inside=bits(z&x)/bits(x)
    w=bits(z)
    if w<=n//2:
        return inside+(1-inside)*(n//2-w)/(n-w)
    return inside*(n//2)/w


def run(n=24,count=128,seed=171224):
    rng=Random(seed)
    k=n//2
    rows=[]
    rejected=0
    while len(rows)<count:
        C=span([rng.getrandbits(n) for _ in range(k)])
        if len(C)<1<<k:
            continue
        d=min(bits(x) for x in C if x)
        S=[sorted(x for x in C if bits(x)==j) for j in (5,6)]
        if d>=5 or not all(S):
            rejected+=1
            continue
        x=rng.choice(sorted(x for x in C if bits(x)==d))
        # Четыре независимые группы по четыре слова, равная смесь весов 5 и 6.
        G=[[rng.choice(rng.choice(S)) for _ in range(4)] for _ in range(4)]
        pairs=[(a,b) for a in G[0] for b in G[1]]
        suffix=[(c,e) for c in G[2] for e in G[3]]
        quality=[]
        signal=[]
        hit=[]
        for a,b in pairs:
            z=a^b
            # Нулевые суммы ставим последними. В среднем их маска равномерна.
            signal.append(abs(bits(z)-n*0.3053654427500732) if z else n)
            quality.append(overlap(z,x,n))
            hit.append(int(any(z^c^e==x and len(span((a,b,c,e)))==16 for c,e in suffix)))
        # Считаем математическое ожидание при равномерном разрешении равенств.
        best=[i for i,t in enumerate(signal) if t==min(signal)]
        def compare(metric):
            return mean(metric),mean(metric[i] for i in best)
        rows.append((d,*compare(quality),*compare(hit),sum(hit)))
    print(f'n={n} k={k} independent codes={count} seed={seed} excluded full-rank codes={rejected}')
    print('d hist',[(d,sum(row[0]==d for row in rows)) for d in range(1,5)])
    print('pools containing the designated minimum in an independent quartet =',sum(row[-1]>0 for row in rows))
    for label,i in [('mask coverage',1),('probability of choosing an extendible pair',3)]:
        diff=[row[i+1]-row[i] for row in rows]
        print(label,'random=%.6f ranked=%.6f diff=%.6f paired_se=%.6f'%(
           mean(row[i] for row in rows),mean(row[i+1] for row in rows),mean(diff),stdev(diff)/len(diff)**.5))
    # Контрольный подсчёт ожидания дополнения для конкретной короткой маски.
    for z in (0,1,3,15,31,63,255):
        masks=[m for m in range(256) if bits(m)==4 and (m&z in (m,z))]
        assert abs(mean(bits(x0 & 37)/3 for x0 in masks)-overlap(z,37,8))<1e-12


if __name__=='__main__':
    run()
