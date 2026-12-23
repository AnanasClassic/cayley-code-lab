from allocdevplan import mode,Path,json,make
RULES={'basic':(0,0),'bit':(11,0),'ordinary':(20,0),'same':(50,0),'random':(52,0),'limit':(53,0),
       'greedy':(54,0),'early':(55,20),'middle':(55,52),'late':(55,92),
       'linear':(56,25),'individual':(34,0),'wander':(24,0),'fraction':(57,0)}
def arms():
    return {f'{key}-{c}-{j}':mode(i,a,j,c)for key,(i,a)in RULES.items()for c in range(4)for j in (128,2048)}
def previous():
    a=json.load(open("tables/costdev-winners.json"))["all"]
    return {'joins':a['1-1'],'loose':a['1-0'],'jcheap':a['4-1'],'jrows':a['0-1']}
if __name__=="__main__":
    d=json.load(open('pointdev.json'))
    assert len(d)==144 and len(RULES)==14
    make('pointdev',[x['id']for x in d],[64722412,64722413],list(arms().values()),.70,25646182)
