from pathlib import Path
from xmake import replace
MODES=['cycleonly','cycleplain','cyclepair','cyclestrict','overlap','overlapraw','overlapall','bandall','concert','cycleeven']
def main():
    s=Path('twin.cpp').read_text()
    tag='    int action=0;'
    s=replace(s,'#include "orbit.hpp"','#include "orbit.hpp"\n#include "bandplan.hpp"')
    s=replace(s,tag,tag+'''
    int weave=0,ballot=0;
    template<int D> proj::Work restricted(const proj::Region&u,const proj::band::Cut&c){
        proj::Matcher<D>matcher(u,best,false,
            [&](const Bits&x,int wt){announce(wt,x);},[&]{tick();});
        proj::band::Search<D>(matcher).run(c);return matcher.work;
    }''')
    s=replace(s,'        if(join>=0){variant="steady";border=reserve;}', '''        if(mode=="overlap"||mode=="overlapraw"||mode=="overlapall"||mode=="bandall"||mode=="concert")
            weave=mode=="overlapraw"?2:mode=="overlapall"?3:mode=="bandall"?4:1;
        if(mode=="cycleonly"||mode=="cycleplain"||mode=="cyclestrict"||mode=="cyclepair"||mode=="concert"||mode=="cycleeven")
            ballot=mode=="cycleonly"?2:mode=="cycleplain"?3:mode=="cyclestrict"?4:mode=="cycleeven"?5:1;
        if(weave||ballot){
            join=32;calibrated=1;reserve=0;symmetry=2;
            paired=ballot==0||ballot==1;
        }
        if(join>=0){variant="steady";border=reserve;}''')
    s=replace(s,'                if(orbitwins)frame=std::move(orbitplan.root);','''                if(orbitwins)frame=std::move(orbitplan.root);
                proj::band::Stairs path;bool selected=false,force_stairs=false;
                if(period&&ballot){
                    proj::Planner fresh(mat,model,*this,(seed+stages)^0xab32604b67ULL,target,depth,even,[&]{tick();});
                    path=proj::band::staircase(fresh,period);
                    force_stairs=ballot==2||ballot==3;
                    if(path.valid()&&(force_stairs||path.value<frame.cost)){
                        frame=std::move(path.root);orbitwins=false;selected=true;
                    }
                    cout<<"BP "<<target<<" "<<path.value<<" "<<selected<<"\\n";
                }''')
    s=replace(s,'if(frame.units.empty()||(adaptive&&frame.cost>threshold','if(frame.units.empty()||(adaptive&&!(selected&&force_stairs)&&frame.cost>threshold')
    s=replace(s,'                    if(orbitwins){','''                    if(selected){
                        path.header();evaluate(frame,model,target,0,period);
                        if(lower<best&&lower<=target)throw logic_error("incomplete prefix proof");
                    }else if(orbitwins){''')
    s=replace(s,'                auto z=price.layer(x.m,level[i],x.tail,x.even);','''                auto z=frame.special==5?proj::Quote{1.,{}}:price.layer(x.m,level[i],x.tail,x.even);''')
    s=replace(s,'''            if(!skip){
                if(x.out.size()<=64)a=part<1>(x,j,next.how,t);
                else a=part<2>(x,j,next.how,t);
            }''','''            bool use=false;
            proj::band::Rule limit;
            proj::band::Bounds bounds(x.m,t);
            if(!skip){
                if(frame.special==5){
                    if(ballot!=3)bounds=proj::band::prefix(x.m,t,n/z,z,W);
                    use=true;
                }else if(weave&&frame.special<4&&t>=4){
                    limit=proj::band::restrict_layer(frame,j,t,W,level);
                    if(limit.active&&limit.fraction<.84){
                        if(weave==1||weave==3)bounds=limit.bounds(x.m,t);
                        use=true;
                    }else{
                        use=weave>=3;
                        limit={};
                    }
                }
                if(use){
                    proj::band::Cut c(bounds);
                    if(!c.ok&&frame.special==5&&ballot==3){
                        bounds=proj::band::prefix(x.m,t,n/z,z,W);c=proj::band::Cut(bounds);
                    }
                    if(c.ok){
                        auto u=proj::band::reorder(x,limit.perm);
                        a=x.out.size()<=64?restricted<1>(u,c):restricted<2>(u,c);
                        cout<<"BH "<<limit.i<<" "<<limit.j<<" "<<c.pairs<<" "<<limit.fraction;
                        for(int h=0;h<t;h++)cout<<" "<<c.w.a[h]<<" "<<c.w.b[h];
                        cout<<"\\n";
                        action=0;next.how={10,frame.special==5?ballot:weave,0};
                    }else use=false;
                }
                if(!use){
                    if(x.out.size()<=64)a=part<1>(x,j,next.how,t);
                    else a=part<2>(x,j,next.how,t);
                }
            }''')
    s=replace(s,'            if(even&&(d&1))d++;','''            if(frame.special==5||(weave&&frame.special<4))d=min(d,W+1);
            if(even&&(d&1))d++;''')
    Path('band.cpp').write_text(s)
    r=Path('twinrun.py').read_text().replace('import twinaudit as exaudit','import bandaudit as exaudit')
    Path('bandrun.py').write_text(r)
    r=Path('twin.sh').read_text().replace('dst=build/twin-','dst=build/band-').replace('twin.cpp','band.cpp').replace('twinaudit','bandaudit').replace('twinrun','bandrun').replace('twingen.py roofgen.py','twingen.py roofgen.py bands.hpp bandplan.hpp bandgen.py bandverify.py')
    r=r.replace('["pair","pairnull","pairEq","pairThree","orbdual"]','["pair","overlap","overlapraw","cycleonly","concert"]')
    Path('band.sh').write_text(r)
if __name__=='__main__':main()
