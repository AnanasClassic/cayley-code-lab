from flatprefix import lattice,points
def basis(W):
    span={0};p=[]
    for u in points(W):
        if u not in span:
            p.append(u);span.update([v^u for v in span])
    assert len(span)==W.bit_count()
    return p
if __name__=="__main__":
    for n in range(1,7):
        for L in lattice(n)[0]:
            for W in L:
                a=basis(W);print(n,len(a),*a)
