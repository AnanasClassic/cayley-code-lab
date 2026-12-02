#pragma once
#include <algorithm>
#include <array>
#include <bit>
#include <chrono>
#include <cstdint>
#include <iostream>
#include <limits>
#include <random>
#include <span>
#include <stdexcept>
#include <string>
#include <vector>

using Bits = unsigned __int128;
using Clock = std::chrono::steady_clock;
constexpr int K = 100, N = 200, target = 32;
constexpr Bits bit(int j) { return Bits(1) << j; }
int wt(Bits v) { return std::popcount(uint64_t(v)) + std::popcount(uint64_t(v >> 64)); }

struct Basis {
    std::array<Bits,K> col;
    std::array<int,N> perm;
};
struct Word { Bits p=0, u=0; };
struct Node { Bits p,u; int last; double score; };
struct Model {
    std::array<double,84> weights;
    double operator()(const std::array<double,5>& features) const {
        double score=0;
        for(int h=0; h<12; ++h) {
            double v=weights[60+h];
            for(int f=0; f<5; ++f) v+=weights[5*h+f]*features[f];
            score+=weights[72+h]*std::max(0.,v);
        }
        return score;
    }
};

void pivot(Basis& b,std::mt19937_64& rng) {
    for(int count=0;count<12;++count) {
        int i,j;
        do { i=rng()%K; j=rng()%K; } while(!(b.col[i]&bit(j)));
        const Bits orig=b.col[i], row=orig^bit(j);
        if(j<64) for(auto& col:b.col) col^=row & (0-Bits((uint64_t(col)>>j)&1));
        else for(auto& col:b.col) col^=row & (0-Bits((uint64_t(col>>64)>>(j-64))&1));
        b.col[i]=orig;
        std::swap(b.perm[K+i],b.perm[j]);
    }
}

Word pairs(const Basis& b) {
    for(int i=0;i<K;++i) {
        if(wt(b.col[i])+1==target) return {b.col[i],bit(i)};
        for(int j=0;j<i;++j) {
            const Bits p=b.col[i]^b.col[j];
            if(wt(p)+2==target) return {p,bit(i)|bit(j)};
        }
    }
    return {};
}

Word beam(const Basis& b,const Model& model,int width,int depth) {
    std::vector<Node> beam{{0,0,-1,0}},next;
    const auto better=[](const Node&a,const Node&b) {
        return a.score==b.score ? a.u<b.u : a.score<b.score;
    };
    next.reserve(K*width);
    for(int d=1;d<=depth;++d) {
        next.clear();
        for(const auto& parent:beam) for(int j=parent.last+1;j<K;++j) {
            const Bits p=parent.p^b.col[j],u=parent.u|bit(j);
            const int pw=wt(p);
            if(pw+d==target) return {p,u};
            int low=K,second=K;
            for(int k=j+1;k<K;++k) {
                const Bits child=p^b.col[k]; const int w=wt(child);
                if(w+d+1==target) return {child,u|bit(k)};
                if(w<low) { second=low; low=w; }
                else if(w<second) second=w;
            }
            if(d<depth && j+1<K) {
                double score=model({double(pw),double(low),double(second),double(K-j-1),double(d)});
                next.push_back({p,u,j,score});
            }
        }
        if(int(next.size())>width) {
            std::nth_element(next.begin(),next.begin()+width,next.end(),better);
            next.resize(width);
        }
        std::sort(next.begin(),next.end(),better);
        beam.swap(next);
    }
    return {};
}

std::string encode(const Basis& b,Word w) {
    static const char digits[]="0123456789abcdef";
    std::array<int,N/4> hex{};
    for(int i=0;i<N;++i) {
        bool on=i<K ? (w.p&bit(i))!=0 : (w.u&bit(i-K))!=0;
        if(on) hex[b.perm[i]/4]|=1<<(b.perm[i]%4);
    }
    std::string result;
    for(auto it=hex.rbegin();it!=hex.rend();++it) result+=digits[*it];
    return result;
}
