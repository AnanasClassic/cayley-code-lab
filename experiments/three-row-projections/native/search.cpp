#include "votes.hpp"
#include <fstream>
#include <numeric>
using Rng = std::mt19937_64;
enum Method {Pairs,Stern,PairsStern,Triples,Proj1,Proj2,Proj3,Proj4,Shift2,Safe,Soft1,Count};

// Each extra three rows splits the old bucket into at most eight sub-buckets.
// Disjoint triplets are the low parity positions in the current permuted basis.
template<int groups,bool shifted=false>
Word projected_triples(const Basis& b) {
    constexpr int size=1<<(3*groups);
    std::array<int16_t,size> head;
    std::array<int16_t,K> next;
    head.fill(-1);
    // Descending insertion order makes bucket positions increase.
    for(int k=K-1;k>=0;--k){
        int key=int(b.col[k] & (size-1));
        next[k]=head[key];head[key]=k;
    }
    for(int i=0;i<K-2;++i)for(int j=i+1;j<K-1;++j){
        Bits pair=b.col[i]^b.col[j];
        int key=int(pair & (size-1));
        if constexpr(shifted)key^=0x2d;
        for(int k=head[key];k>=0;k=next[k]){
            if(k<=j)continue;
            Bits p=pair^b.col[k];
            if(wt(p)+3<=target)return {p,bit(i)|bit(j)|bit(k)};
        }
    }
    return {};
}
struct Hit {Word w;int depth;};
Hit run(Method m,Basis& b,Rng& rng){
    for(int depth=0;depth<8192;++depth){
        if(depth)pivot(b,rng);
        if(m!=Stern){
            Cache<Save::none> cache;
            auto w=pair_pass<Save::none,true>(b,cache);
            if(w.u)return {w,depth};
        }
        Word w;
        switch(m){
        case Stern:case PairsStern:w=stern(b);break;
        case Triples:w=triples(b);break;
        case Proj1:w=projected_triples<1>(b);break;
        case Proj2:w=projected_triples<2>(b);break;
        case Proj3:w=projected_triples<3>(b);break;
        case Proj4:w=projected_triples<4>(b);break;
        case Safe:w=safe_triples(b);break;
        case Soft1:w=projected_triples<1>(b);if(!w.u)w=triples(b);break;
        case Shift2:w=projected_triples<2,true>(b);break;
        default:break;
        }
        if(w.u)return {w,depth};
    }
    throw std::runtime_error("basis cap");
}
struct Start{unsigned seed;Basis b;};
int main(int argc,char** argv){
    if(argc!=2 && argc!=3)return 2;
    const int arms=argc==3 ? Count : Shift2+1;
    std::ifstream input(argv[1]);int n=0;input>>n;
    if(n<=0)return 3;
    std::vector<Start> starts(n);
    for(auto& s:starts){
        input>>s.seed;for(auto& i:s.b.perm)input>>i;
        int r,k;input>>r>>k;if(r!=K||k!=K)return 4;
        for(auto& x:s.b.col){
            std::string hex;input>>hex;x=0;
            for(char c:hex)x=x*16+(c<='9'?c-'0':c-'a'+10);
        }
    }
    if(!input)return 5;
    Rng order(7305);std::shuffle(starts.begin(),starts.end(),order);
    for(const auto& s:starts){
        std::vector<int> methods(arms);std::iota(methods.begin(),methods.end(),0);
        std::array<std::string,Count> words;std::array<std::array<long long,9>,Count> times;
        for(int rep=-1;rep<9;++rep){
            std::shuffle(methods.begin(),methods.end(),order);
            for(int m:methods){
                Basis b=s.b;Rng rng(s.seed);
                asm volatile("" : : "m"(b),"m"(rng) : "memory");
                auto t=Clock::now();auto result=run(Method(m),b,rng);
                asm volatile("" : : "m"(result),"m"(b.perm) : "memory");
                auto ns=std::chrono::duration_cast<std::chrono::nanoseconds>(Clock::now()-t).count();
                auto word=encode(b,result.w);
                if(rep<0)words[m]=word;
                else{
                    if(words[m]!=word)throw std::runtime_error("unstable witness");
                    times[m][rep]=ns;
                }
            }
        }
        for(int m:methods){
            std::cout<<s.seed<<' '<<m<<' '<<words[m];
            for(auto ns:times[m])std::cout<<' '<<ns;
            std::cout<<'\n';
        }
    }
}
