// Same repetition-aware walk as bundle.cpp, plus optional exploration on
// the opposite projection and a time-matched two-stage control.
#define BUNDLE_LIBRARY
#include "bundle.cpp"
#include "companion.hpp"
using namespace opposite;
struct Guard {
    string desc,base;int view=0,radius=0,rounds=0,steps=0,cut=0;
    explicit Guard(string t):desc(t){
        size_t j=desc.find("-w-");if(j==string::npos)throw logic_error("base label");
        base=desc.substr(j+1);t=desc.substr(0,j);
        replace(t.begin(),t.end(),'-',' ');
        istringstream opt(t);string key;opt>>key>>view>>radius>>rounds>>steps>>cut;
        if(!opt||key!="g"||view<0||view>4||radius<0||radius>4||rounds<0||steps<0||cut<1||cut>66)
            throw logic_error("settings");
    }
    void before(Code&c,U seed)const{
        Bits zone;
        if(view!=3)zone=repeated(c);
        if(view==2)zone=replica(c.n,zone.wt(),seed^1293314ULL);
        Projection p(c,zone);
        Walk solver(p);solver.debug=getenv("VALIDATE");solver.logging=true;
        solver.end=c.limit*.75;
        solver.exact(radius);
        cout<<"F exact "<<p.m<<" "<<p.s<<" "<<p.kernel.size()<<" "<<p.rank<<" "<<solver.complete<<" "<<solver.best;
        for(int i=0;i<5;i++)cout<<" "<<solver.counts[i];
        cout<<" "<<c.elapsed()<<"\n";
        solver.halt=false;
        solver.run(rounds,steps,cut,seed^582381ULL);
        cout<<"F end "<<solver.passes<<" "<<solver.swaps<<" "<<solver.comparisons<<" "<<solver.candidates<<" "<<solver.full<<" "
            <<solver.best<<" "<<solver.min_out<<" "<<c.best<<" "<<c.elapsed()<<"\n";
    }
    void run(Bundle&s,U seed,const string& file)const{
        // common prefix and main phase use independent copies of the walk RNG
        if(view==4){
            double stop=min(s.limit*.75,rounds*.001);
            auto first=make_unique<Bundle>(file,seed^582381ULL,s.start,stop);
            ostringstream buf;buf<<setprecision(12);
            auto old=cout.rdbuf(buf.rdbuf());
            try{first->start_search("w-1-0"+base.substr(base.find('-',base.find('-',2)+1)));}
            catch(...){cout.rdbuf(old);throw;}
            cout.rdbuf(old);
            string line;istringstream input(buf.str());
            while(getline(input,line)){
                if(line.size()<3||line[0]!='W')continue;
                istringstream z(line);char key;double t;int w;
                z>>key>>t>>w;if(w>=s.best)continue;
                Bits x;
                for(int l=0;l<w;l++){int i;z>>i;x.flip(i-1);}
                s.verify(x,w);s.best=w;
                cout<<line<<"\nF prefix "<<t<<" "<<w<<"\n";
            }
            cout<<"F timed "<<stop<<" "<<first->bases<<" "<<first->quick<<" "<<s.best<<" "<<s.elapsed()<<'\n';
        }else if(view)before(s,seed);
        s.start_search(base);
    }
};
#ifndef GUARDS_LIBRARY
int main(int argc,char**argv){
    try{
        if(argc<5)throw runtime_error("guards H method seed seconds [origin] [rounds]");
        double start=argc>=6&&stod(argv[5])!=0?stod(argv[5]):now();cout<<setprecision(12);
        U seed=stoull(argv[3]);
        auto s=make_unique<Bundle>(argv[1],seed,start,stod(argv[4]));
        if(argc>=7&&stoll(argv[6]))s->budget_bases=stoll(argv[6]);
        Guard(argv[2]).run(*s,seed,argv[1]);
    }catch(const exception&e){cerr<<e.what()<<endl;return 2;}return 0;
}
#endif
