#include <type_traits>
#include "sum_linear.hpp"
#include <ctime>
// Identical timer boundaries and common code for both search methods.
template<class T> void trial(const char* path, U seed, int rounds, int extra) {
    constexpr bool linear=is_same_v<T, Linear>;
    double start=now();
    auto ptr=make_unique<T>(path,seed,start,86400.);
    auto& x=*ptr;
    int w=min(x.r,clamp(int(round(log2(max(1,bin(x.k/2))))),6,16));
    int slots=1<<w;
    size_t scratch=8*x.k+12*slots, allocated=sizeof(T)-sizeof(Code);
    if constexpr(linear) {
        x.prepare(w);
        slots=x.suffixes;
        scratch=x.scratch();
        allocated+=scratch;
    } else x.null_rng.seed(seed^1489154);
    x.singles_pairs();
    int initial=x.best;
    double cpu=double(clock())/CLOCKS_PER_SEC;
    double t=now();
    if constexpr(linear) x.run(15,4,0,rounds,0);
    else x.template run<Direct::SIEVE>(w,15,4,0,rounds);
    double end=now();
    cpu=double(clock())/CLOCKS_PER_SEC-cpu;
    int best=x.best;
    auto checks=x.checks, inserts=x.inserts, queries=x.queries;
    if(x.bases!=rounds || x.k<32) throw logic_error("unexpected panel");
    double ts=now();
    for(int i=0;i<extra;i++){
        if constexpr(linear) x.sweep(15);
        else x.template sweep<Direct::SIEVE>(w,15,[](U,int){},0);
    }
    double te=now();
    cout<<"B "<<x.n<<" "<<x.k<<" "<<w<<" "<<slots<<" "<<scratch<<" "<<allocated
        <<" "<<x.bases<<" "<<x.swaps<<" "<<checks<<" "<<inserts<<" "<<queries<<" "<<initial
        <<" "<<best<<" "<<x.best<<" "<<x.checks-checks<<" "<<t-start<<" "<<end-t
        <<" "<<end-start<<" "<<cpu<<" "<<te-ts<<" "<<sizeof(Code)<<" "<<x.h.capacity()*sizeof(Bits)<<"\n";
}
int main(int argc,char** argv){
    if(argc!=6 || getenv("VALIDATE"))return 2;
    cout<<setprecision(13);
    string name=argv[2];
    if(name!="linear" && name!="sum")return 2;
    (name=="linear"?trial<Linear>:trial<Direct>)(argv[1],stoull(argv[3]),stoi(argv[4]),stoi(argv[5]));
}
