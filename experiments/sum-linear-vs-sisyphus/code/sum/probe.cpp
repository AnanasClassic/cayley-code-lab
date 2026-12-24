// Development calibration, outside the measurement panel. No timings from
// these cases are used as evidence for the final comparison.
#include <type_traits>
#include "sum_linear.hpp"
template<class Solver>
__attribute__((noinline)) double measure(Solver& x,int w,int iters,int variant,U seed) {
    x.windows.seed(seed);
    if constexpr (is_same_v<Solver,Linear>) x.prepare(w,variant);
    x.checks=0;
    double t=now();
    for(int i=0;i<iters;++i){
        if constexpr(is_same_v<Solver,Linear>) x.sweep(15);
        else x.template sweep<Direct::SIEVE>(w,15,[](U,int){},0);
    }
    return 1e6*(now()-t)/iters;
}
int main(int argc,char** argv){
    const U seed=31216;
    for(int arg=1;arg<argc;++arg){
        auto d=make_unique<Direct>(argv[arg],seed,now(),99999.);
        auto l=make_unique<Linear>(argv[arg],seed,now(),99999.);
        int k=d->k,w=min(d->r,clamp(int(round(log2(max(1,bin(k/2))))),6,16));
        int mid=max(0,w-Linear::ceil_log2(k));
        int iters=max(10,min(1200,6000000/max(1,bin(k/2))));
        vector<int> top;
        for(int v=-3;v<3;++v) top.push_back(clamp(mid+v,0,w));
        mt19937 rng(123);
        for(int j=0;j<4;++j){
            shuffle(top.begin(),top.end(),rng);
            vector<pair<int,double>> times;
            auto start=[&](){return measure(*d,w,iters,0,seed+j);};
            double time=start(); auto expected=d->checks; int best=d->best;
            for(int t:top) {
                double val=measure(*l,w,iters,t,seed+j);
                if (l->checks!=expected || l->best!=best) throw logic_error("probe mismatch");
                times.emplace_back(t,val);
            }
            time=(time+start())/2;
            sort(times.begin(),times.end());
            cerr<<"dev n="<<d->n<<" k="<<k<<" b="<<w<<" us="<<time<<" iters="<<iters;
            for(auto [t,val]:times) cerr<<" P="<<(1<<t)<<" x"<<setprecision(3)<<time/val;
            cerr<<"\n";
        }
    }
}
