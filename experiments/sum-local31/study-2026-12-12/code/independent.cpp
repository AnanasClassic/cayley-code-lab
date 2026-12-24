// Exclusion certificate for all smaller weights on disjoint even groups.
// This verifier reads no search profiles or list policies. Each complete
// pattern is generated exactly once from a choice of groups and singletons.
#include <iostream>
#include <vector>
#include <algorithm>
#include <stdexcept>
#include <cstdint>
using namespace std;
using U=uint64_t;
struct Witness{
    vector<U> T;
    vector<vector<vector<U>>> L;
    vector<U> freecols;
    U generated=0,probes=0,stored=0;
    bool insert=false;
    void put(U z){
        generated++;
        U x=z*0x8db3db47fa2994adull;
        x^=x>>29;x*=0xe3f4c59f123a344dull;x^=x>>32;
        size_t i=(__uint128_t(x)*T.size())>>64;
        while(T[i]){
            probes++;
            if(T[i]==z+1)throw runtime_error("collision below claimed distance");
            if(++i==T.size())i=0;
        }
        if(insert){T[i]=z+1;stored++;}
    }
    void singles(U z,int first,int need){
        if(!need){put(z);return;}
        int last=int(freecols.size())+1-need;
        if(need==1){
            for(int i=first;i<last;i++)put(z^freecols[i]);
        }else for(int i=first;i<last;i++)singles(z^freecols[i],i+1,need-1);
    }
    void groups(U z,int first,int need,int ones){
        if(!need){singles(z,0,ones);return;}
        for(size_t i=first;i<L.size();i++){
            int last=min(need,(int)L[i].size()-1);
            for(int s=1;s<=last;s++)
                for(U h:L[i][s])groups(z^h,int(i+1),need-s,ones);
        }
    }
    void run(){
        int g,f,a,b;U minCount;
        if(!(cin>>g>>f>>a>>b>>minCount)||g<0||f<0||a<0||b<a||!minCount||minCount>90000000)
            throw runtime_error("input");
        T.resize(31+minCount*3/2);
        L.resize(g);
        for(auto&w:L){
            int n=0;cin>>n;
            if(n<2||n>12)throw runtime_error("size");
            vector<U> V(n);for(U&x:V)cin>>x;
            w.resize(n/2+1);
            for(int j=1;j<1<<n;j++){
                int k=__builtin_popcount(j);
                if(k&1)continue;
                U z=0;
                for(int h=0;h<n;h++)if(j&(1<<h))z^=V[h];
                w[k/2].push_back(z);
            }
        }
        freecols.resize(f);for(U&v:freecols)cin>>v;
        for(int w=0;w<=b;w++){
            U expected=0;cin>>expected;
            U t=generated;
            insert=w<=a;
            for(int h=w%2;h<=min(w,f);h+=2)groups(0,0,(w-h)/2,h);
            if(!cin||generated-t!=expected)throw runtime_error("cardinality");
        }
        if(stored!=minCount)throw runtime_error("storage");
        cout<<generated<<" "<<stored<<" "<<probes<<"\n";
    }
};
int main(){
    try{Witness v;v.run();}
    catch(const exception&e){cerr<<e.what()<<"\n";return 2;}
}
