#include <type_traits>
#include "sum_linear.hpp"

template<class Method>
int solve(const char* file,U seed,double origin,double seconds,long long rounds,
          int width,int tau,int steps,int shift,int period) {
    auto ptr=make_unique<Method>(file,seed,origin,seconds);
    auto& x=*ptr;
    if (!width) width=clamp(int(round(log2(max(1,bin(x.k/2))))),6,16);
    width=min(width,x.r);
    if(width<0||width>16||steps<0||steps>512||shift<0||shift>x.k-x.k/2||period<0)
        throw runtime_error("options");
    if(x.k<32&&!period)period=1;
    if constexpr(is_same_v<Method,Linear>) x.prepare(width);
    else x.null_rng.seed(seed^1489154);
    x.singles_pairs();
    if(getenv("VALIDATE")) x.validate_basis();
    if constexpr(is_same_v<Method,Linear>) x.run(tau,steps,shift,rounds,period);
    else x.template run<Direct::SIEVE>(width,tau,steps,shift,rounds,period);
    x.stats();
    return 0;
}
int main(int argc,char** argv) {
    try {
        if(argc<5)throw runtime_error("Usage: sum H {sum|linear}-0-15-4 seed seconds [start] [rounds]");
        double origin=argc>=6?stod(argv[5]):now();
        U seed=stoull(argv[3]);double limit=stod(argv[4]);
        long long rounds=argc>=7?stoll(argv[6]):(1LL<<61);
        if(getenv("ROUNDS"))rounds=stoll(getenv("ROUNDS"));
        string mode=argv[2];replace(mode.begin(),mode.end(),'-',' ');
        istringstream opt(mode);string method;int width=12,tau=15,steps=4,shift=0,period=0;
        opt>>method>>width>>tau>>steps>>shift>>period;cout<<setprecision(12);
        if(method!="sum" && method!="linear") throw runtime_error("expected sum or linear");
        auto fn=method=="linear"?solve<Linear>:solve<Direct>;
        return fn(argv[1],seed,origin,limit,rounds,width,tau,steps,shift,period);
    } catch(const exception& e) {cerr<<e.what()<<endl;return 2;}
}
