#pragma once
#include "classic.hpp"
constexpr Bits group_mask(){
    Bits first=0;
    for(int i=0;i<100;i+=3)first|=bit(i);
    return first;
}
// 33 disjoint triples plus the one remaining coordinate.
inline int differing_groups(Bits v){
    return wt((v | (v>>1) | (v>>2)) & group_mask());
}
Word safe_triples(const Basis& b){
    for(int i=0;i<K-2;++i)for(int j=i+1;j<K-1;++j){
        Bits root=b.col[i]^b.col[j];
        for(int k=j+1;k<K;++k){
            Bits p=root^b.col[k];
            if(differing_groups(p)>target-3)continue;
            if(wt(p)+3<=target)return {p,bit(i)|bit(j)|bit(k)};
        }
    }
    return {};
}
