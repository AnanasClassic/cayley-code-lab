import csv,os,subprocess,statistics
from pathlib import Path
def run():
    rows=list(csv.DictReader(open('results/raw.csv')))
    assert len(rows)==480
    with open('results/cli.csv','w') as out:
        w=csv.writer(out)
        w.writerow('matrix n k seed rounds first best sum_s linear_s ratio'.split())
        for j in range(0,len(rows),4):
            ts={}
            for r in rows[j:j+2]:
                mode=r['method']
                binary='build/sum8192' if mode=='sum' else 'build/sum'
                args=[binary,'H/'+r['matrix'],mode+'-0-15-4',r['seed'],'86400']
                lines=subprocess.check_output(args,text=True,env=dict(os.environ,ROUNDS=r['rounds'])).splitlines()
                s=lines[-1].split()
                assert s[0]=='S' and s[1:6]==[r[x] for x in 'bases swaps checks inserts queries'.split()]
                assert min(int(a.split()[2]) for a in lines if a.startswith('W '))==int(r['best'])
                ts[mode]=float(s[-1])
            w.writerow([r[key] for key in 'matrix n k seed rounds'.split()]+[rows[j]['method'],r['best'],ts['sum'],ts['linear'],ts['sum']/ts['linear']])
            out.flush()
def stats():
    data=list(csv.DictReader(open('results/cli.csv')))
    assert len(data)==120
    for n in ('600','1200','2400','4080','all'):
        print(n,statistics.geometric_mean(float(r['ratio']) for r in data if n=='all' or r['n']==n))
if __name__=='__main__':run();stats()
