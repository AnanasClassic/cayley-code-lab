// Parity-augmented and componentwise projection covers for binary codes.
// Input: H only for automatic distance, or H and a threshold for certification.
#include "layers.hpp"
using namespace layers;
struct Layer: Cover{
    using Cover::Cover;
    U seed=0;
    int samples=0,pool=0,proposals=0,packs=0;
    Certificate design(Packing &mat,int W,int B,string method){
        Global a(mat,W,[&]{tick();});
        if(method=="hybrid"){a.initial();a.fullsets(false,k);a.global(1);}
        else if(method=="classic"){a.initial();a.fullsets(true,k);a.separate(true);}
        else if(method=="bz"||method=="same"||method=="balanced"||method=="reduced")a.run(method,B);
        else a.global();
        if(a.best.cost>=inf||!a.best.b)throw runtime_error("profile cost limit");
        Certificate c;c.plain(a,method=="bz"?"bz":"plain");
        if(method=="combined"||method=="partition"||method=="parity"||method=="parity1"){
            if(c.cost){
                Library lib(mat,*this,seed,[&]{tick();});
                int probes=int(clamp<I>(c.cost/1200,420,320000));
                if(method!="partition")lib.generate(probes);
                Synthesis f(lib,a,c);f.solve(B,method);
                pool+=lib.pool;samples+=lib.tried;proposals+=f.proposals;packs+=f.packs;
            }
        }else if(method!="optimal"&&method!="classic"&&method!="hybrid"&&method!="same"&&method!="balanced"&&method!="reduced"&&method!="bz")throw runtime_error("method");
        c.validate(mat,a,W);visits+=a.visits;tick();
        return c;
    }
    void fixed(Packing &mat,string method,int W,int B,bool plan){
        cap=W;
        double st=elapsed();auto c=design(mat,W,B,method);
        vector<System> systems(c.cells.size());
        for(size_t j=0;j<c.cells.size();j++)prepare(mat,c.cells[j].region.t,systems[j]);
        total_cost=clamp_cost(Wide(total_cost)+c.cost);
        c.print(W);
        cout<<"F "<<c.name<<" "<<samples<<" "<<pool<<" "<<proposals<<" "<<packs<<"\n";
        plan_time+=elapsed()-st;tick();
        if(plan)return;
        st=elapsed();
        for(size_t i=0;i<systems.size();i++){
            auto &u=c.cells[i];int s=u.size(),q=u.q;
            if(method=="bz"){q+=k-s;s=k;}
            I start=completed+batch;
            if(r<=64)enumerate<1>(systems[i],s,q);
            else if(r<=128)enumerate<2>(systems[i],s,q);
            else if(r<=192)enumerate<3>(systems[i],s,q);
            else enumerate<4>(systems[i],s,q);
            if(completed+batch-start!=u.cost)throw logic_error("layer list size");
            tick();
        }
        kernel_time+=elapsed()-st;
        covered=W;
    }
    void report(const Packing &mat,bool timeout,bool plan_only){
        double duration=elapsed();
        string status=timeout?"timeout":plan_only?"plan":winners.empty()?"lower":"exact";
        cout<<"R "<<status<<" "<<n<<" "<<k<<" "<<covered<<" "<<(winners.empty()?0:best)
           <<" "<<winners.size()<<" "<<completed+batch<<" "<<total_cost<<" "<<plan_time
           <<" "<<kernel_time<<" "<<wall_first<<" "<<wall_best<<" "<<duration<<" "
           <<mat.calls<<" "<<mat.fail<<" "<<mat.aug<<" "<<visits<<"\n";
        for(auto &x:winners){
            cout<<"W";
            for(int i=0;i<n;i++)if((x[i>>6]>>(i&63))&1)cout<<" "<<i+1;
            cout<<"\n";
        }
    }
    void runlayer(string method,int W,int B,bool plan_only){
        bool automatic=W<0,timeout=false;int w=automatic?guess():W;
        Packing mat(generator(),k);
        try{
            do {
                fixed(mat,method,w,B,plan_only);
                if(!automatic||plan_only||!winners.empty()||w==n)break;
                w++;
            }while(true);
        }catch(Timeout&){timeout=true;}
        report(mat,timeout,plan_only);
    }
};
#ifndef LAYER_LIBRARY
int main(int argc,char**argv){
    try{
        if(argc<6)throw runtime_error("layer H method W B seconds [origin] [seed] [plan|run]");
        cout<<setprecision(12);
        double start=argc>6&&stod(argv[6])!=0?stod(argv[6]):now();
        U seed=argc>7?stoull(argv[7]):458669;
        auto solver=make_unique<Layer>(argv[1],seed,start,stod(argv[5]));
        solver->seed=seed;
        solver->runlayer(argv[2],stoi(argv[3]),stoi(argv[4]),argc>8&&string(argv[8])=="plan");
    }catch(const exception&e){cerr<<e.what()<<endl;return 2;}
}
#endif
