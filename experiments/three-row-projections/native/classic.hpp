#pragma once
#include "reuse.hpp"
Word singles(const Basis& b) {
    for(int i=0;i<K;++i)
        if(wt(b.col[i])+1==target)return {b.col[i],bit(i)};
    return {};
}
Word triples(const Basis& b) {
    for(int i=0;i<K-2;++i)for(int j=i+1;j<K-1;++j){
        const Bits root=b.col[i]^b.col[j];
        const auto vroot=load_col(&root);
        int k=j+1;
        for(;k+16<=K;k+=16) {
            const auto v=count_sixteen(vroot,&b.col[k]);
            const auto hit=vceqq_u8(v,vdupq_n_u8(target-3));
            if(vmaxvq_u8(hit)){
                alignas(16) uint8_t lanes[16];vst1q_u8(lanes,hit);
                int ix=k;while(!lanes[ix-k])++ix;
                return {root^b.col[ix],bit(i)|bit(j)|bit(ix)};
            }
        }
        for(;k<K;++k)if(wt(root^b.col[k])+3==target)
            return {root^b.col[k],bit(i)|bit(j)|bit(k)};
    }
    return {};
}
// Stern 2+2. The low eight current parity positions are the zero window.
// Buckets retain all collisions, including duplicate keys within a half.
Word stern(const Basis& b) {
    constexpr int half=K/2, entries=half*(half-1)/2;
    std::array<int16_t,256> head;head.fill(-1);
    std::array<int16_t,entries> next;
    std::array<uint8_t,entries> left_i,left_j;
    std::array<Bits,entries> parity;
    int pos=0;
    for(int i=1;i<half;++i)for(int j=0;j<i;++j,++pos){
        Bits p=b.col[i]^b.col[j];const uint8_t key=p;
        parity[pos]=p;next[pos]=head[key];head[key]=pos;
        left_i[pos]=i;left_j[pos]=j;
    }
    for(int i=half+1;i<K;++i)for(int j=half;j<i;++j){
        Bits right=b.col[i]^b.col[j];
        for(int p=head[uint8_t(right)];p>=0;p=next[p]){
            Bits x=right^parity[p];
            if(wt(x)+4==target)return {x,bit(left_i[p])|bit(left_j[p])|bit(i)|bit(j)};
        }
    }
    return {};
}
Word look8(const Basis& b,const Minima& m) {
    Cursor cur;
    for(int i=0;i<K-1;++i){
        double score=m.low[i];
        if(score>=cur.roots.back().rank)continue;
        int q=3;
        while(q && score<cur.roots[q-1].rank){cur.roots[q]=cur.roots[q-1];--q;}
        cur.roots[q]={i,m.own[i],m.low[i],m.second[i],score};
    }
    cur.j=cur.roots[0].j+1;
    return cur.scan<false>(b,8);
}
