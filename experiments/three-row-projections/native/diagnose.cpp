#include "votes.hpp"
#include <fstream>
#include <numeric>
// No target supplied. Maintain the best nonzero word actually observed.
int main(int argc,char** argv){
    if(argc!=2)return 2;
    std::ifstream src(argv[1]);int total;src>>total;
    for(int n=0;n<std::min(total,128);++n){
        int seed,r,k;Basis b;src>>seed;for(auto& i:b.perm)src>>i;
        src>>r>>k;if(r!=100||k!=100)return 3;
        for(auto& col:b.col){std::string h;src>>h;col=0;for(char c:h)col=col*16+(c<='9'?c-'0':c-'a'+10);}
        std::array<int,7> best;best.fill(201);
        std::array<Word,7> witness;
        auto improve=[&](int a,Word w,int weight){
            if(weight<best[a]){best[a]=weight;witness[a]=w;}
        };
        for(int i=0;i<K;++i)improve(0,{b.col[i],bit(i)},1+wt(b.col[i]));
        best[1]=best[0];witness[1]=witness[0];
        for(int i=0;i<K;++i)for(int j=0;j<i;++j){
            Bits p=b.col[i]^b.col[j];improve(1,{p,bit(i)|bit(j)},2+wt(p));
        }
        for(int a=2;a<7;++a){best[a]=best[1];witness[a]=witness[1];}
        std::array<int,6> kept{},hit{};
        for(int i=0;i<K;++i)for(int j=i+1;j<K;++j)for(int k=j+1;k<K;++k){
            Bits p=b.col[i]^b.col[j]^b.col[k];
            int weight=3+wt(p),lb=3+differing_groups(p);
            Word w{p,bit(i)|bit(j)|bit(k)};
            for(int q=0;q<5;++q)if((p&((1<<(3*q))-1))==0){
                kept[q]++;hit[q]+=weight==32;
                // q=0,1,2,3 go to slots 2..5; q=4 only has diagnostics.
                if(q<4)improve(2+q,w,weight);
            }
            if(lb<=32){++kept[5];hit[5]+=weight==32;}
            if(lb<best[6])improve(6,w,weight);
        }
        if(best[2]!=best[6] || hit[0]!=hit[5])return 4;
        std::cout<<seed;
        for(int a=0;a<7;++a)std::cout<<' '<<best[a]<<' '<<encode(b,witness[a]);
        for(int a=0;a<6;++a)std::cout<<' '<<kept[a]<<' '<<hit[a];
        std::cout<<'\n';
    }
}
