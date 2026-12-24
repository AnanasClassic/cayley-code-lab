#include <type_traits>
#include "sum_linear.hpp"
#include <cassert>
int main(int argc,char**argv){
    assert(argc==6);
    U seed=stoull(argv[2]); int rounds=stoi(argv[3]),extra=stoi(argv[4]),expected=stoi(argv[5]);
    auto p=make_unique<Direct>(argv[1],seed,now(),86400.);
    auto q=make_unique<Linear>(argv[1],seed,now(),86400.);
    auto& a=*p;auto& b=*q;
    int w=min(a.r,clamp(int(round(log2(max(1,bin(a.k/2))))),6,16));
    b.prepare(w);a.singles_pairs();b.singles_pairs();
    assert(a.best==b.best);
    long long quads=0,additional=0;
    for(int i=0;i<rounds+extra;i++){
        if(i<rounds){
            a.next(4); b.next(4);
            assert(!memcmp(a.f,b.f,a.k*sizeof(int)) && !memcmp(a.p,b.p,a.r*sizeof(int)));
            assert(!memcmp(a.a,b.a,a.k*sizeof(Bits)));
        }
        a.trace.clear();b.trace.clear();
        a.sweep<Direct::SIEVE>(w,15,[](U,int){},0);
        b.sweep(15);
        sort(a.trace.begin(),a.trace.end());sort(b.trace.begin(),b.trace.end());
        assert(a.trace==b.trace && a.best==b.best && a.checks==b.checks);
        if(i<rounds) quads+=a.trace.size(); else additional+=a.trace.size();
        if(i+1==rounds)assert(a.best==expected);
    }
    cout<<"OK "<<quads<<" "<<additional<<" "<<a.best<<"\n";
}
