// Independent projection-kernel tests and timings.
#include "projected.hpp"
using namespace proj;
template<int D> void one(Cover*s,const Region&r,int t,int mode,int p,int b,int emit,int reps){
    int bound=s->n+1; long long hits=0;
    double start=now();
    Matcher<D> v(r,bound,emit,[&](const Bits&x,int weight){
        s->verify(x,weight);
        bound=min(bound,weight);hits++;
        if(emit==1){
            cout<<"X ";
            for(int j=0;j<s->n;j++)cout<<int(x.at(j));
            cout<<"\n";
        }
    },[&]{s->tick();});
    for(int i=0;i<reps;i++)v.run(t,Split{mode,p,b});
    double elapsed=now()-start;
    cout<<"Y "<<r.m<<" "<<r.c<<" "<<r.tail<<" "<<int(r.even)<<" "<<t<<" "<<mode<<" "<<p<<" "<<b<<" "<<v.work.builds<<" "<<v.work.probes<<" "<<v.work.encounters<<" "<<v.work.matches<<" "<<v.work.tests<<" "<<v.work.peak<<" "<<hits<<" "<<bound<<" "<<elapsed<<" "<<reps<<"\n";
}
int main(int argc,char**argv){
    try{
        if(argc!=3)throw runtime_error("projtest H seed < requests");
        auto s=make_unique<Cover>(argv[1],stoull(argv[2]),now(),180.);
        auto g=s->generator();
        cout<<setprecision(12);
        int start,m,t,mode,p,b,emit,reps;
        while(cin>>start>>m>>t>>mode>>p>>b>>emit>>reps){
            vector<int>ud;
            if(start<0){
                for(int j=0;j<m;j++){int x;if(!(cin>>x))throw runtime_error("positions");ud.push_back(x);}
            }else for(int j=0;j<m;j++)ud.push_back((start+j)%s->n);
            Region r(g,s->k,ud);
            if(s->n-m<=64)one<1>(s.get(),r,t,mode,p,b,emit,reps);
            else one<2>(s.get(),r,t,mode,p,b,emit,reps);
        }
    }catch(const Timeout&){cerr<<"time limit"<<endl;return 3;}
    catch(const exception&e){cerr<<e.what()<<endl;return 2;}
}
