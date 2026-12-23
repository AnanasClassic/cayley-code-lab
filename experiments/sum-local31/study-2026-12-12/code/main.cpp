#include "fast.hpp"
#include "prefix.hpp"
#include <sstream>
int main(int argc,char** argv){
    try{
        if(argc<5)throw runtime_error("Usage: search H mode seed seconds [start] [rounds]");
        double origin=argc>=6?stod(argv[5]):now();
        U seed=stoull(argv[3]);double limit=stod(argv[4]);
        long long rounds=argc>=7?stoll(argv[6]):(1LL<<61);
        if(getenv("ROUNDS"))rounds=stoll(getenv("ROUNDS"));
        string mode=argv[2];replace(mode.begin(),mode.end(),'-',' ');
        istringstream opt(mode);string method;int width=12,tau=15,steps=4,shift=0,period=0;
        opt>>method>>width>>tau>>steps>>shift>>period;cout<<setprecision(12);
        Direct x(argv[1],seed,origin,limit);
        if(width==0)width=clamp(int(round(log2(max(1,bin(x.k/2))))),6,16);
        width=min(width,x.r);
        if(width<0||width>16||steps<0||steps>512||shift<0||shift>x.k-x.k/2)throw runtime_error("options");
        if(x.k<32&&!period)period=1;
        x.null_rng.seed(seed^1489154);x.singles_pairs();
        if(x.getenv_verify)x.validate_basis();
        if(method=="branch" || method=="diag" || method=="vote" || method=="joint" || method=="mix" || method=="blank" || method=="tail" || method=="rl"){
            Branch v(x,seed,method);v.run();
        }else if(method=="mlp"||method=="perm"){
            x.learn(width,tau,seed,method=="perm");
            x.run<Direct::NET>(width,tau,steps,shift,rounds,period);
        }else if(method=="rand"){
            double prob=0;
            for(int i=0;i<=24;i++)for(int j=0;j<=24;j++)if(i+j<=tau)prob+=x.mass(i)*x.mass(j);
            x.run<Direct::RAND>(width,lround(prob*65536),steps,shift,rounds,period);
        }else if(method=="chain")x.run<Direct::CHAIN>(width,tau,steps,0,rounds,period);
        else if(method=="hash")x.run<Direct::HASH>(width,tau,steps,shift,rounds,period);
        else if(method=="sum")x.run<Direct::SIEVE>(width,tau,steps,shift,rounds,period);
        else throw runtime_error("unknown method");
        x.stats();
    }catch(const exception& e){cerr<<e.what()<<endl;return 2;}
}
