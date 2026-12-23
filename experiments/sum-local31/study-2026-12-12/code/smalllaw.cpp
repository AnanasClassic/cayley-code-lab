// Independent enumeration with pivot tests directly on H, in fixed coordinates.
#include <cstdint>
#include <vector>
#include <map>
#include <string>
#include <iostream>
#include <fstream>
#include <stdexcept>
using namespace std;
using U=uint32_t;
int main(int argc,char** argv){
    if(argc!=3)return 1;
    ifstream f(argv[1]);vector<U> h;
    string s;int n=0;
    while(f>>s){
        n=s.size();if(n>30)throw runtime_error("n");
        U m=0;for(int a=0;a<n;a++)if(s[a]=='1')m|=1u<<a;
        h.push_back(m);
    }
    if(h.size()>31)throw runtime_error("m");
    U S=0;ifstream g(argv[2]);int z;
    while(g>>z)S|=1u<<(z-1);
    U cols[32]={};
    for(int j=0;j<n;j++)for(unsigned i=0;i<h.size();i++)if(h[i]>>j&1)cols[j]|=1u<<i;
    auto rank=[&](U x){
        U b[32]={};int r=0;
        while(x){
            int j=__builtin_ctz(x);x&=x-1;
            U y=cols[j];
            while(y){
                int i=__builtin_ctz(y);
                if(b[i])y^=b[i];else{b[i]=y;r++;break;}
            }
        }
        return r;
    };
    U all=(1u<<n)-1;
    int r=rank(all);
    map<int,map<int,pair<int,int>>> states;
    for(U x=(1u<<r)-1;x<=all;){
        int phi=0;
        for(U row:h){int u=__builtin_popcount(row&x);phi+=u*(u-1)/2;}
        auto& p=states[__builtin_popcount(x&S)][phi];
        ++p.first;
        p.second+=(rank(x)==r);
        U u=x&-x,v=u+x;x=v+(((x^v)/u)>>2);
    }
    cout<<"a,phi,subsets,bases\n";
    for(auto& q:states)for(auto& u:q.second)cout<<q.first<<","<<u.first<<","<<u.second.first<<","<<u.second.second<<endl;
}
