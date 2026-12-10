#include <cstdint>
struct Bits { uint64_t lo,hi; };
inline int weight(Bits x){return __builtin_popcountll(x.lo)+__builtin_popcountll(x.hi);}
inline Bits add(Bits a,Bits b){return {a.lo^b.lo,a.hi^b.hi};}
// Exact B0/B1/B2 for up to 128 check bits. Also return a feasible suffix.
extern "C" void scores(int n,const Bits* x,int k,const Bits* free,int depth,int* out){
    for(int t=0;t<n;++t){
        int best=weight(x[t]),first=-1,second=-1;
        for(int i=0;depth>=1&&i<k;i++){
            Bits y=add(x[t],free[i]);
            int w=1+weight(y);
            if(w<best){best=w;first=i;second=-1;}
            for(int j=0;depth>=2&&j<i;j++){
                w=2+weight(add(y,free[j]));
                if(w<best){best=w;first=i;second=j;}
            }
        }
        out[3*t]=best;out[3*t+1]=first;out[3*t+2]=second;
    }
}
