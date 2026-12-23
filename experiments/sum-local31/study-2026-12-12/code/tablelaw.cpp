// Independent simulations, each systematic generator is sampled only once.
#include <cstdint>
#include <random>
#include <iostream>
#include <array>
#include <algorithm>
#include <iomanip>
#include <vector>
#include <cassert>
#include <cmath>
using U=std::uint64_t;
struct Bin{int n,one; U key[8];};
int main(int argc,char **argv){
    const int trials=argc==1?20000:std::stoi(argv[1]);
    constexpr int sizes[][3]={{6,1,24},{12,3,22},{23,5,20},{46,7,18},{65,8,17},{92,9,16},{129,10,15}};
    double choose[65][66]{};
    for(int i=0;i<=64;i++){
        choose[i][0]=1;
        for(int j=1;j<=i;j++)choose[i][j]=choose[i-1][j-1]+choose[i-1][j];
    }
    for(auto &cfg:sizes){
        const int L=cfg[0],h=cfg[1],w=cfg[2],B=1<<h;
        std::mt19937_64 gen(5762321967ULL+h);
        double pass[6][2]{};
        for(int a=2;a<=4;a++)for(int b=0;b<=1;b++)
            for(int i=0;i<=6;i++)for(int j=0;j<=w-a-b-i;j++)
                pass[a][b]+=std::ldexp(choose[16][i]*choose[64-16-h][j],h-64);
        std::vector<Bin> table(B);
        U x[130]{},y[130]{};
        long long T=0,n1=0,sum=0,sq=0;
        double ss=0,ss2=0,sp=0;
        std::array<int,13> hist{};
        for(int z=0;z<trials;z++){
            for(auto&u:table)u.n=u.one=0;
            for(int i=1;i<L;i++){x[i]=gen();y[i]=gen();}
            // The zero is a label, paired with a nonzero row to give a singleton.
            for(int i=0;i<L-1;i++)for(int j=i+1;j<L;j++){
                U k=x[i]^x[j];auto& u=table[k&(B-1)];
                if(u.n>=8)continue;
                u.key[u.n++]=k;u.one+=!i;
            }
            for(auto&u:table){T+=u.n;n1+=u.one;}
            long long hits=0;double cond=0;
            for(int i=0;i<L-1;i++)for(int j=i+1;j<L;j++){
                U k=y[i]^y[j];const int base=(i?3:2);
                for(int off=0;off<2;off++){
                    auto&u=table[(k&(B-1))^off];
                    cond+=u.one*pass[base][off]+(u.n-u.one)*pass[base+1][off];
                    for(int t=0;t<u.n;t++){
                        U d=k^u.key[t];
                        hits+=(__builtin_popcountll(d)+base+int(t>=u.one)<=w)
                          & (__builtin_popcount((d>>h)&65535)<=6);
                    }
                }
            }
            hist[std::min<long long>(12,hits)]++;
            sum+=hits;sq+=hits*hits;ss+=cond;ss2+=cond*cond;sp+=1-std::exp(-cond);
        }
        std::cout<<std::setprecision(16)<<L<<' '<<h<<' '<<w<<' '<<trials<<' '<<T<<' '<<n1<<' '<<sum<<' '<<sq<<' '<<ss<<' '<<ss2<<' '<<sp;
        for(auto c:hist)std::cout<<' '<<c;
        std::cout<<std::endl;
    }
}
