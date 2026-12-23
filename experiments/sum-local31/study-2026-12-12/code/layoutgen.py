from pathlib import Path
from xmake import replace
import random,json
from prepare import digest
def build():
    txt=Path('mergecost.hpp').read_text()
    txt=replace(txt,'        if(kind<2)return', '''        if(kind==4&&rule<2)return {huge,0.,0.,0.};
        if(kind<2)return''')
    Path('layoutcost.hpp').write_text(txt)
    s=Path('pairselect.hpp').read_text().replace('mergecost.hpp','layoutcost.hpp')
    start=s.index('    int m=r.m,c=r.c-int(r.even);');stop=s.index('template<int D>',start)
    s=s[:start]+'''    if(action<50||action>63)throw logic_error("factorial arm");
    int m=r.m,c=r.c-int(r.even);
    // 0,1,2 = volume path, at most three ranks, one rank.
    int backend=(action>=57),strategy=(action-50)%7;
    int geometry=strategy==0||strategy==3?1:strategy==1||strategy==4||strategy==6?2:0;
    Population pop(r,t);
    Decision d;d.predicted=pop.layers[t];d.atoms=pop.natom;d.residual=pop.leftover;
    Model md{m,t,c,D,r.tail,backend?4:2,MAXREC,d.predicted/C(m,t)};
    auto cheap=md;cheap.kind=0;
    // 0 1 2 minimize volume, store the smaller list.
    // 3 4 5 use the same cuts but price both orientations.
    // 6 optimizes both cuts and orientations within a fixed layout.
    d.cuts=price_shape(strategy==6?md:cheap,geometry);
    if(!d.cuts.valid())throw logic_error("infeasible");
    if(strategy<6){
        auto &a=d.cuts;double price=0.;
        auto hits=[&](int i,int x){
            double u=0.;
            for(int j=0;j<x;j++)u+=C(i+j-1,i-1)*C(m-i-j,t-i);
            return u;
        };
        for(int j=1;j<t;j++){
            int x=a.b[j],y=a.b[j+1];
            if(!x||y==m-t+1)continue;
            double L=C(j+x-1,j),R=C(m-j-y,t-j);
            double N=hits(j,x)-hits(j+1,y);
            auto value=[&](double A,double B,int flip){
                if(A>MAXREC)return huge;
                auto f=md.line(j,2*backend+flip,md.cls(A));
                return f.start+A*f.build+B*f.probe+N*f.pair;
            };
            auto F=value(L,R,0),G=value(R,L,1);
            bool flip=strategy<3?R<L:G<F;
            a.rule[j]=2*backend+flip;price+=flip?G:F;
        }
        a.price=price;
    }
    return d;
}
'''+s[stop:]
    Path('layoutchoose.hpp').write_text(s)
    s=Path('mergehold.cpp').read_text().replace('pairhold.hpp','layoutchoose.hpp')
    Path('layout.cpp').write_text(s)
    s=Path('mergehold.py').read_text()
    a=s.index('BASE=');b=s.index('def run(')
    s=s[:a]+"""BASE={p+'-'+tag:150+7*h+i for h,p in enumerate(('sweep','hist'))for i,tag in enumerate(('vol','three','one','orient-vol','orient-three','orient-one','fit-three'))}
def rules(m,t):
    return {k:(v,0,0,0)for k,v in BASE.items()}
"""+s[b:]
    s=replace(s,"            for t in range(2,min(16,m)+1):","            for t in range(2,min(8,m)+1):")
    a=s.index('def generate(');b=s.index('def execute(')
    s=s[:a]+'''def generate(label):
    src=json.load(open('results/mergehold/plan.json'))
    rng=random.Random(710813500)
    for a in src['groups']:
        for w in a['views']:w['rules']=rules(len(w['U']),w['t'])
        a['schedule']=[]
        for i in range(3):
            systems=src['builds'][:];rng.shuffle(systems)
            for compiler in systems:
                order=[[idx,k]for idx,w in enumerate(a['views'])for k in w['rules']]
                rng.shuffle(order);a['schedule'].append([i,compiler,order])
    # Interleave the repeated-coordinate instances across tasks without
    # looking at their observed layer counts or results.
    rng.shuffle(src['groups'])
    freq=[v for v in src['groups']if 'hold12'in v['name']]
    rest=[v for v in src['groups']if not 'hold12'in v['name']]
    src['groups']=freq+rest
    folder=Path('results',label);folder.mkdir(parents=True,exist_ok=True)
    s=json.dumps(src,separators=(',',':'))+'\\n'
    f=folder/'plan.json'
    if f.exists():assert f.read_text()==s
    f.write_text(s)
    print(label,len(src['groups']),digest(s.encode()))
'''+s[b:]
    Path('layout.py').write_text(s)
    s=Path('mergehold.sh').read_text().replace('mergehold','layout').replace('pairhold.hpp','layoutchoose.hpp').replace('mergecost.hpp','layoutcost.hpp')
    Path('layout.sh').write_text(s)
    s=Path('mergehaudit.py').read_text().replace('from mergehold import','from layout import')
    Path('layoutaudit.py').write_text(s)
if __name__=='__main__':build()
