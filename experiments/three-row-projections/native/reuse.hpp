#pragma once
#include "prefix.hpp"
#include <arm_neon.h>

enum class Save { none, minima, table };
struct Minima {
    alignas(16) uint8_t own[K], low[K], second[K];
    void begin(int i,int weight) { own[i]=weight; low[i]=second[i]=K; }
    void add(int j,uint8_t w) {
        const auto best=low[j];
        second[j]=std::min(second[j],std::max(best,w));
        low[j]=std::min(best,w);
    }
    void add16(int j,uint8x16_t w) {
        const auto best=vld1q_u8(low+j);
        vst1q_u8(second+j,vminq_u8(vld1q_u8(second+j),vmaxq_u8(best,w)));
        vst1q_u8(low+j,vminq_u8(best,w));
    }
};
struct Table {
    uint8_t own[K];
    alignas(16) uint8_t row[K][112];
    void reduce(Minima& m) const {
        for(int i=0;i<K;++i) {
            m.begin(i,own[i]);
            int j=0;
            for(;j+16<=i;j+=16)m.add16(j,vld1q_u8(row[i]+j));
            for(;j<i;++j)m.add(j,row[i][j]);
        }
    }
};
struct Empty {};
template<Save s> using Cache=std::conditional_t<s==Save::none,Empty,std::conditional_t<s==Save::table,Table,Minima>>;

inline uint8x16_t load_col(const Bits* p) { return vld1q_u8(reinterpret_cast<const uint8_t*>(p)); }
inline uint8x16_t count_bytes(uint8x16_t root,const Bits* p) {
    return vcntq_u8(veorq_u8(root,load_col(p)));
}
// Pairwise adds pack one 0..100 weight per lane, in original candidate order.
inline uint8x16_t count_four(uint8x16_t root,const Bits* p) {
    return vpaddq_u8(vpaddq_u8(count_bytes(root,p),count_bytes(root,p+1)),
                     vpaddq_u8(count_bytes(root,p+2),count_bytes(root,p+3)));
}
inline uint8x16_t count_sixteen(uint8x16_t root,const Bits* p) {
    return vpaddq_u8(vpaddq_u8(count_four(root,p),count_four(root,p+4)),
                     vpaddq_u8(count_four(root,p+8),count_four(root,p+12)));
}
template<Save s,bool simd>
Word pair_pass(const Basis& b,Cache<s>& c) {
    if constexpr(s==Save::none && !simd)return pairs(b);
    for(int i=0;i<K;++i) {
        const auto pi=b.col[i];
        const int pw=wt(pi);
        if(pw+1==target)return {pi,bit(i)};
        if constexpr(s==Save::minima)c.begin(i,pw);
        if constexpr(s==Save::table)c.own[i]=pw;
        int j=0;
        if constexpr(simd) {
            const auto vi=load_col(&b.col[i]);
            for(;j+16<=i;j+=16) {
                auto w=count_sixteen(vi,&b.col[j]);
                const auto hit=vceqq_u8(w,vdupq_n_u8(target-2));
                if(vmaxvq_u8(hit)) {
                    alignas(16) uint8_t lanes[16];vst1q_u8(lanes,hit);
                    int k=0;while(!lanes[k])++k;
                    return {pi^b.col[j+k],bit(i)|bit(j+k)};
                }
                if constexpr(s==Save::minima)c.add16(j,w);
                if constexpr(s==Save::table)vst1q_u8(c.row[i]+j,w);
            }
        }
        for(;j<i;++j) {
            const auto p=pi^b.col[j];const int w=wt(p);
            if(w+2==target)return {p,bit(i)|bit(j)};
            if constexpr(s==Save::minima)c.add(j,w);
            if constexpr(s==Save::table)c.row[i][j]=w;
        }
    }
    return {};
}

// Same bounds, ordering and strict tie handling as Cursor::rank_to.
void rank_minima(Cursor& cur,const Minima& m,const Model& net,const Bounds& bound) {
    for(int i=0;i<K-1;++i) {
        int pw=m.own[i],lo=m.low[i],second=m.second[i];
        if(pw>=35 && pw<=99 && (pw-35)%4==0 && bound.lb[i][(pw-35)/4]>cur.roots.back().rank)continue;
        const double rank=net({double(pw),double(lo),double(second),double(K-i-1),1.});
        ++cur.scored;
        if(rank>=cur.roots.back().rank)continue;
        int q=3;while(q && rank<cur.roots[q-1].rank){cur.roots[q]=cur.roots[q-1];--q;}
        cur.roots[q]={i,pw,lo,second,rank};
    }
    cur.next_root=K-1;cur.j=cur.roots.front().j+1;
}
template<Save s>
void rank_after(Cursor& cur,const Basis& b,const Cache<s>& c,const Model& net,const Bounds& bound) {
    if constexpr(s==Save::none)cur.rank_to(b,net,bound,K-1);
    else if constexpr(s==Save::minima)rank_minima(cur,c,net,bound);
    else { Minima m;c.reduce(m);rank_minima(cur,m,net,bound); }
}
