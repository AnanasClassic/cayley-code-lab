"""Common end-to-end harness for calibrated joins, parity covers, and orbit tests."""
from xmake import replace
from pathlib import Path
OPTIONS='steady samebases nostair stdcolex eqblend refpb eoptimal eclassic'.split()
# KERNEL -1 retains original histogram. Zero orbit disables orbit aggregation.
MODES={
    'oldplus':(32,0,0,0),'oldprice':(37,0,0,0),'newprice':(37,1,0,0),'cheap':(30,1,0,0),
    'adapt':(32,1,0,0),'faces':(33,1,0,0),'linear':(31,1,0,0),'eqadapt':(32,1,1,0),
    'orbbasic':(32,1,0,1),'orbdual':(32,1,0,2),'orbslack':(32,1,0,3),'orbfull':(32,1,1,3),
    'orbrequired':(32,1,0,4),'onlyslack':(32,1,0,5),
    'fastthree':(33,1,0,3),'fasteqthree':(33,1,1,3),'fastdp':(37,1,1,3),'fastone':(31,1,1,3),
}
def generate():
    x=Path('pmodel.hpp').read_text()
    x=replace(x,'#include "projected.hpp"','#include "projected.hpp"\n#include "pairselect.hpp"')
    x=replace(x,'        auto one=[&]', '''        if(style==9){
            // For global cover construction use the price of a single cheap
            // feasible shape. Expensive alternatives are selected only on use.
            cost::Model md{m,t,c-even,1+(n-m>64),extra,3,MAXREC,1./tags};
            auto shape=cost::price_shape(md,1);
            if(!shape.valid()&&t>=9&&t<=12)shape=md.solve();
            if(shape.valid()){
                q.ns=shape.price;
                q.how={9,0,0};
            }
            if(!extra)slot=q;
            return q;
        }
        auto one=[&]''')
    Path('roofprice.hpp').write_text(x)
    x=Path('edgeframe.hpp').read_text().replace('"pmodel.hpp"','"roofprice.hpp"')
    Path('roofframe.hpp').write_text(x)
    s=Path('edge.cpp').read_text().replace('"edgeframe.hpp"','"roofframe.hpp"')
    s=replace(s,'#include "edgeplan.hpp"','#include "edgeplan.hpp"\n#include "orbit.hpp"')
    s=replace(s,'int projected=0;', '''int projected=0;
    int join=-1,calibrated=0,reserve=0,symmetry=0;
    proj::cost::Decision saved;
    int action=0;''')
    s=replace(s,'        matcher.run(t,how);', '''        action=0;
        if(t<2||join<0){matcher.run(t,how);}
        else{
            action=join;
            // Spend no time optimizing the smallest layers.
            if(t<=4)action=30;
            try{
                saved=proj::cost::choose_plan(u,t,action,D);
            }catch(const logic_error&){
                // If this comparator has no admissible table, allow the full
                // memory-constrained optimizer. Log every such substitution.
                saved=proj::cost::choose_plan(u,t,37,D);action=37;
            }
            proj::cost::invoke(matcher,t,saved);
        }''')
    s=replace(s,'int W, int kind=0){','int W, int kind=0, int z=1){')
    s=replace(s,'int d=(credit+b-1)/b;','int d=(credit*z+b-1)/b;')
    s=replace(s,'            cout<<"Y "', '''            if(!skip&&action){
                cout<<"D "<<action<<" "<<saved.manual;
                for(int h=1;h<=t;h++)cout<<" "<<saved.cuts.b[h];
                for(int h=1;h<t;h++)cout<<" "<<saved.cuts.rule[h];
                cout<<"\\n";
                next.how={9,action,saved.manual};
            }
            cout<<"Y "''')
    s=replace(s,'if(lower<best&&lower<=W-int(kind==1))','if(z==1&&lower<best&&lower<=W-int(kind==1))')
    choices='\n'.join('        if(mode=="'+key+'"){join='+str(j)+';calibrated='+str(c)+';reserve='+str(e)+';symmetry='+str(o)+';}'for key,(j,c,e,o)in MODES.items())
    s=replace(s,'        if(border)variant="steady";',choices+'''
        if(join>=0){variant="steady";border=reserve;}
        if(border)variant="steady";''')
    s=replace(s,'if(variant=="equalcut")uniform=true;','if(variant=="equalcut")uniform=true;\n        if(calibrated)how=9;')
    s=replace(s,'int duplicates=0;', '''int period=symmetry?orbit::detect(mat.g,*this):0;
            int duplicates=0;''')
    s=replace(s,'if(mode!="eqforce"&&duplicates', 'if(symmetry<4&&mode!="eqforce"&&duplicates')
    s=replace(s,'if(tiny||(adaptive&&estimate<=600000&&mode!="eqforce"))', 'if(tiny||(symmetry<4&&adaptive&&estimate<=600000&&mode!="eqforce"))')
    s=replace(s,'                auto frame=producer.obtain(usepar,uniform);', '''                proj::Frame frame;
                orbit::Plan orbitplan;
                // Separate random generator, so failed symmetry probes cannot
                // change which ordinary covers are available as controls.
                if(period){
                    proj::Planner rotated(mat,model,*this,(seed+stages)^0x4ab287cec35ULL,target,depth,even,[&]{tick();});
                    orbitplan=orbit::select(rotated,period,symmetry>=2,symmetry>=3,proj::none,symmetry==5);
                }
                if(!orbitplan.valid()||symmetry<4)frame=producer.obtain(usepar,uniform);''')
    s=replace(s,'if(border&&(mode=="eqforce"||mode=="eqtest"||estimate>18000000)){','if(border&&(!orbitplan.valid()||frame.cost<2.*orbitplan.value)&&(mode=="eqforce"||mode=="eqtest"||estimate>18000000)){')
    s=replace(s,'                plan_time+=elapsed()-start;tick();', '''                bool orbitwins=orbitplan.valid()&&orbitplan.value<frame.cost;
                if(orbitwins)frame=std::move(orbitplan.root);
                plan_time+=elapsed()-start;tick();''')
    s=replace(s,'adaptive&&frame.cost>threshold&&!(mode=="eqforce"&&route2.chosen)','adaptive&&frame.cost>threshold&&!(mode=="eqforce"&&route2.chosen)&&!(orbitwins&&symmetry>=4)')
    s=replace(s,'                    if(!route2.chosen)evaluate(frame,model,target);','''                    if(orbitwins){
                        orbitplan.header();evaluate(frame,model,target,0,period);
                        if(orbitplan.S>=0&&lower<best&&lower<=target){
                            auto &im=orbitplan.image;
                            double begun=elapsed();im.run(*this);kernel_time+=elapsed()-begun;tick();
                            lower=min(best,target+1);if(even&&(lower&1))lower++;
                            lower=min(best,lower);
                            cout<<"I "<<im.count<<" "<<im.accepted<<" "<<im.checked<<" "<<lower<<" "<<elapsed()<<"\\n";
                        }
                        if(lower<best&&lower<=target)throw logic_error("incomplete orbit proof");
                    }else if(!route2.chosen)evaluate(frame,model,target);''')
    Path('roof.cpp').write_text(s)
if __name__=='__main__':generate()
