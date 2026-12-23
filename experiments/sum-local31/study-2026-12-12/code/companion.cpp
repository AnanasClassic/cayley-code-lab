#include "companion.hpp"
#include <sstream>
using namespace opposite;
int main(int argc,char**argv){
    try{
        if(argc<6)throw runtime_error("companion H mode seed seconds [origin] [repeat count]");
        double origin=stod(argv[5]);if(!origin)origin=now();
        U seed=stoull(argv[3]);double limit=stod(argv[4]);
        auto c=make_unique<Code>(argv[1],seed,origin,limit);
        cout<<setprecision(12);
        string s=argv[2];replace(s.begin(),s.end(),'-',' ');
        istringstream opt(s);
        int select,radius,rounds,steps,cut;
        string key;opt>>key>>select>>radius>>rounds>>steps>>cut;
        if(!opt||key!="o"||select<0||select>4||radius<0||radius>4||rounds<0||steps<0||cut<1||cut>66)
            throw logic_error("settings");
        Bits zone;
        if(select==1||select==2)zone=repeated(*c);
        if(select==3){
            Relations rel;rel.discover(c->h,c->n,c->r,10,20,seed^518218761ULL);
            Frozen p;p.choose(*c,rel,c->k,1,seed^89491221ULL,getenv("VALIDATE"));
            zone=closure(*c,p.columns);
        }
        if(select==4){
            string v;opt>>v;
            if(int(v.size())!=c->n||v.find_first_not_of("01")!=string::npos)throw logic_error("zone");
            for(int i=0;i<c->n;i++)if(v[i]=='1')zone.flip(i);
        }
        if(select==2)zone=replica(c->n,zone.wt(),seed^1293314ULL);
        c->singles_pairs();
        Projection p(*c,zone);
        Walk solver(p);solver.debug=getenv("VALIDATE");solver.logging=true;
        solver.exact(radius);
        cout<<"F exact "<<p.m<<" "<<p.s<<" "<<p.kernel.size()<<" "<<p.rank<<" "<<solver.complete<<" "<<solver.best;
        for(int i=0;i<5;i++)cout<<" "<<solver.counts[i];
        cout<<" "<<c->elapsed()<<"\n";
        // An unfinished exact phase caused by a large output may still be followed by the walk.
        solver.halt=false;
        solver.run(rounds,steps,cut,seed^582381ULL);
        cout<<"F end "<<solver.passes<<" "<<solver.swaps<<" "<<solver.comparisons<<" "<<solver.candidates<<" "<<solver.full<<" "
            <<solver.best<<" "<<solver.min_out<<" "<<c->best<<" "<<c->elapsed()<<"\n";
        c->bases=solver.passes+1;c->inserts=solver.examined;c->swaps=solver.swaps;
        c->quick=solver.comparisons;c->checks+=solver.examined+solver.full;
        c->stats();
    }catch(const exception&e){cerr<<e.what()<<endl;return 2;}
}
