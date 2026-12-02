#include <algorithm>
#include <bit>
#include <cstdint>
// All arguments are contiguous numpy arrays. The final numeric feature is the
// length of the explicit completion using zero or one legal free coordinate.
extern "C" void features(int n,const uint64_t* states,const uint64_t* free_cols,int anchor,float* out){
    for(int row=0; row<n; ++row){
        auto lo=states[2*row],hi=states[2*row+1];
        int w=std::popcount(lo)+std::popcount(hi);
        uint8_t distances[100]; int best=101,second=101;
        for(int j=0;j<100;++j){
            int d=(j==anchor)?101:1+std::popcount(lo^free_cols[2*j])+std::popcount(hi^free_cols[2*j+1]);
            distances[j]=d;
            if(d<best){second=best;best=d;}else if(d<second)second=d;
        }
        int closest=0,near2=0,near4=0;
        for(auto d:distances){closest+=d==best;near2+=d<=best+2;near4+=d<=best+4;}
        float* dest=out+7*row;
        dest[0]=w;dest[1]=best;dest[2]=second;dest[3]=closest;dest[4]=near2;
        dest[5]=near4;dest[6]=std::min(w,best);
    }
}
