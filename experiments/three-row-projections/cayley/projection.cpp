#include <array>
#include <bit>
#include <cstdint>

struct Index {
    std::array<uint64_t,200> cols;
    std::array<std::array<int,4096>,5> head;
    std::array<std::array<int,100>,5> next;
    Index(const uint64_t* free_cols,int excluded) {
        for(int i=0;i<200;++i)cols[i]=free_cols[i];
        for(int q=0;q<5;++q){
            const int mask=(1<<(3*q))-1;
            head[q].fill(-1);
            for(int j=99;j>=0;--j)if(j!=excluded){
                int key=cols[2*j]&mask;
                next[q][j]=head[q][key];head[q][key]=j;
            }
        }
    }
};
extern "C" Index* create_index(const uint64_t* cols,int excluded){return new Index(cols,excluded);}
extern "C" void drop_index(Index* index){delete index;}
extern "C" long long evaluate(const Index* index,const uint64_t* states,int count,int q,int offset,
        int16_t* bounds,int16_t* choice,int16_t* weights) {
    long long checks=count;
    const int mask=(1<<(3*q))-1;
    for(int i=0;i<count;++i){
        auto lo=states[2*i],hi=states[2*i+1];
        int best=std::popcount(lo)+std::popcount(hi),win=-1;
        weights[i]=best;
        int key=(lo^offset)&mask;
        for(int j=index->head[q][key];j>=0;j=index->next[q][j]){
            ++checks;
            int w=1+std::popcount(lo^index->cols[2*j])+std::popcount(hi^index->cols[2*j+1]);
            if(w<best){best=w;win=j;}
        }
        bounds[i]=best;choice[i]=win;
    }
    return checks;
}

// Compute the exact certificate if one exists within budget. A rejected
// extra column disagrees in too many disjoint groups to fit the budget.
using Bits = unsigned __int128;
constexpr Bits group_mask(){
    Bits m=0;for(int i=0;i<100;i+=3)m|=Bits(1)<<i;return m;
}
int weight(Bits x){return std::popcount(uint64_t(x))+std::popcount(uint64_t(x>>64));}
extern "C" long long safe_guard(const Index* index,const uint64_t* states,int count,int budget,
        int16_t* bounds,int16_t* choice){
    long long checked=count;
    for(int i=0;i<count;++i){
        Bits s=Bits(states[2*i]) | (Bits(states[2*i+1])<<64);
        int best=weight(s),win=-1;
        for(int j=index->head[0][0];j>=0;j=index->next[0][j]){
            Bits p=s ^ (Bits(index->cols[2*j]) | (Bits(index->cols[2*j+1])<<64));
            int lower=weight((p | (p>>1) | (p>>2)) & group_mask());
            if(lower+1>budget || lower+1>=best)continue;
            ++checked;
            int w=1+weight(p);
            if(w<best){best=w;win=j;}
        }
        bounds[i]=best;choice[i]=win;
    }
    return checked;
}
