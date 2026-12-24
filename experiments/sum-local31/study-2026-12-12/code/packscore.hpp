#pragma once
#include <array>
#include <cstdint>
#include <algorithm>
#include <cmath>
#include <stdexcept>
namespace packscore{
struct Tail{
    // At most c nonzero groups, occasionally c+1, with the mixing
    // probability chosen to preserve the uniform-background pass rate.
    int c=0;
    uint64_t fraction=0;
    static long double binom(int n,int j){
        long double p=1.;for(int i=1;i<=j;i++)p=p*(n+1-i)/i;
        return p;
    }
    static long double mass(int t,int p,int j){
        return binom(t,j)*std::pow(std::ldexp(1.L,p)-1,j)*std::ldexp(1.L,-t*p);
    }
    static long double rate(int tau){
        long double z=0.;
        for(int i=0;i<=tau;i++)z+=mass(64,1,i);
        return z;
    }
    void init(int tau,int p,int count){
        if(p<1||p>5||count<1||p*count>64||tau<0||tau>32)throw std::logic_error("packed tail");
        if(p==1&&count==64){c=tau;fraction=0;return;}
        long double y=rate(tau);
        for(int i=0;i<=count;i++){
            long double a=mass(count,p,i);
            if(y>=a){y-=a;continue;}
            if(i==0){c=0;fraction=0;return;}
            c=i-1;fraction=uint64_t(std::ldexp(std::clamp(y/a,0.L,1.L),63));return;
        }
        throw std::logic_error("failed tail");
    }
    int pick(uint64_t u)const{return c+int((u>>1)<fraction);}
};
struct Filter{
    uint64_t selected=~uint64_t(0),start=~uint64_t(0);
    int order=1,used=64,first=0,stops=1,step=1;
    Tail tail;
    // The run of 'length' consecutive slots beginning at base is
    // partitioned into complete blocks of p forms each.
    void assign(int tau,int addr,int base,int length,int p,bool grouped){
        if(p<1||p>5||length%p)throw std::logic_error("malformed active run");
        int begin=base+std::max(0,(addr-base+p-1)/p)*p;
        int n=(base+length-begin)/p;
        if(n<=0)throw std::logic_error("short active run");
        int g=std::min(n,64/p);
        first=begin;stops=1+n-g;step=p;
        used=g*p;order=grouped?p:1;
        start=0;
        for(int i=0;i<used;i+=order)start|=uint64_t(1)<<i;
        selected=~uint64_t(0)>>(64-used);
        tail.init(tau,order,used/order);
    }
    template<int D> inline uint64_t bits(uint64_t x)const{
        if constexpr(D==1)return x;
        if constexpr(D==2)return (x|(x>>1))&start;
        uint64_t y=x|(x>>1);
        if constexpr(D==3)return (y|(x>>2))&start;
        y|=y>>2;
        if constexpr(D==4)return y&start;
        return (y|(x>>4))&start;
    }
#if defined(__AVX512VPOPCNTDQ__) && !defined(SCALAR)
    template<int D> inline __m512i lanes(__m512i x)const{
        if constexpr(D==1)return x;
        const __m512i m=_mm512_set1_epi64(start);
        __m512i y=_mm512_or_si512(x,_mm512_srli_epi64(x,1));
        if constexpr(D==2)return _mm512_and_si512(y,m);
        if constexpr(D==3)return _mm512_and_si512(m,_mm512_or_si512(y,_mm512_srli_epi64(x,2)));
        y=_mm512_or_si512(y,_mm512_srli_epi64(y,2));
        if constexpr(D==5)y=_mm512_or_si512(y,_mm512_srli_epi64(x,4));
        return _mm512_and_si512(y,m);
    }
#endif
};
} // namespace packscore
