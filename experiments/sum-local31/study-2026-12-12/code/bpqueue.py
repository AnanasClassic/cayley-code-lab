"""Spread the longest missing repetitions first. Units remain one (H, seed)."""
import qecaudit as q
import sys
n=2;loads=[0.]*n
todo=[[]for _ in loads]
for e in sorted(q.entries,key=lambda z:('BP-OSD'in z['local'],-z['local']['BP-100']['seconds'])):
    i=loads.index(min(loads));todo[i].append(e);loads[i]+=e['local']['BP-100']['seconds']
if __name__=="__main__":
    rank=int(sys.argv[1])
    print("counts",list(map(len,todo)),"100-time",loads,"jobs",rank,[a['id']for a in todo[rank]],flush=True)
    q.by={a['id']:a for a in todo[rank]}
    # The helper's iterator shuffles before sorting. Keep the queue in its planned order.
    q.ready();q.qm.loadq()
    from pathlib import Path
    import json
    for j,r in enumerate(todo[rank]):
        i=r["id"];m="BP-OSD";p=Path("results/ghext")/(m+'-'+i+'.json')
        if p.exists():q.verify(json.loads(p.read_bytes()));continue
        print("start",i,flush=True)
        a=q.fixed(m,i);q.verify(a)
        tmp=p.with_suffix(".tmp");tmp.write_text(json.dumps(a,separators=(',',':'))+"\n");tmp.replace(p)
        print(j,m,i,a['events'][-1][1],round(a['seconds'],3),flush=True)
