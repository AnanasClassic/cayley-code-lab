from genplan import *
def dataset():
    a=[dict(x,J=0,L=0,z=0) for x in json.load(open('manifest.json')) if x['stage']=='val' or x['stage']=='tune' and int(x['id'][-2:])<10 or x['stage']=='structured' and x['family']!='QC(4,8)']
    for x in a:
        if x['k']/x['n']>.56:x['stratum']='high'
        elif x['k']/x['n']<.45:x['stratum']='low'
        else:x['stratum']='mid'
    Path('lane.json').write_text(json.dumps(a,indent=2));return [x['id']for x in a]
def j(m=0,g=3,t=20,s=4,r=100,x=50,b=64,d=0):
    return '-'.join(map(str,('l',m,g,t,s,r,x,b,d)))
def modes():
    return list(dict.fromkeys(['sd-0-14-4-50-0',G(b=0),G(0,b=0)]+
            [j(m,g,t)for m in (0,1)for g in(3,4)for t in range(17,23)] +
            [j(1,g,t,r=r)for g in(3,4)for t in (19,21) for r in(50,150)]+
            [j(m,3,t,b=96)for m in (0,1)for t in (32,33,34,35)]+
            [j(0,3,20,s=s)for s in(1,2,6)]+[j(0,3,20,x=x)for x in (45,55)]+
            [j(0,3,20,d=d)for d in(1,2,3)]+[j(0,4,t,b=128)for t in (45,46,47)]))
if __name__=='__main__':make('lane',dataset(),[99277103,99277104],modes(),1.15,61882)
