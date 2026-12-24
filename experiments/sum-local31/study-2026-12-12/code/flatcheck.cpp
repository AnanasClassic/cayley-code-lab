// Independent finite checks over F_2. Output is the complete small histogram of
// weight enumerators of unions of two affine flats; flatverify.py takes maxima.
#include <cstdint>
#include <cassert>
#include <array>
#include <unordered_set>
#include <map>
#include <algorithm>
#include <numeric>
#include <iostream>
#include <fstream>
#include <vector>
#include <string>
using namespace std;
using U=uint64_t;
using Vec=vector<int>;
using Bag=unordered_set<U>;
inline U shiftset(U a,int v){
    U u=0;
    while(a){int b=__builtin_ctzll(a);u|=U(1)<<(b^v);a&=a-1;}
    return u;
}
inline int pop(U b){return __builtin_popcountll(b);}
inline U all(int r){return (r==6)?~U(0):(U(1)<<(1<<r))-1;}
void pairs(int r,ostream &out){
    U wt[8]{};
    for(int v=0;v<(1<<r);v++)wt[pop(v)]|=U(1)<<v;
    Bag spans{1}; // The zero-dimensional subspace.
    for(int u=0;u<r;u++){
        int h=r-u;
        vector<U> flats;
        Bag next;
        for(U a:spans){
            assert(pop(a)==(1<<u));
            U left=all(r);
            while(left){
                int b=__builtin_ctzll(left);
                U y=shiftset(a,b);
                assert((left&y)==y);
                flats.push_back(y);
                left^=y;
                if(b)next.insert(a|y);
            }
        }
        // Code the r+1 histogram bins in a mixed integer with six bits per bin.
        Bag types;U numdis=0,numov=0;
        for(size_t i=0;i<flats.size();i++)for(size_t j=0;j<=i;j++){
            U v=flats[i]|flats[j];bool dis=!(flats[i]&flats[j]);
            if(dis)numdis++;else numov++;
            U w=dis?1:0;
            for(int t=0;t<=r;t++)w=(w<<6)+pop(wt[t]&v);
            types.insert(w);
        }
        vector<U> order(types.begin(),types.end());sort(order.begin(),order.end());
        for(U w:order){
            Vec a(r+1);
            for(int t=r;t>=0;t--){a[t]=w&63;w>>=6;}
            out<<r<<" "<<h<<" "<<w;
            for(int k:a)out<<" "<<k;
            out<<"\n";
        }
        cout<<"pairs "<<r<<" "<<h<<" "<<flats.size()<<" "<<numdis<<" "<<numov<<" "<<order.size()<<"\n";
        spans.swap(next);
    }
}
using Costs=array<int,4>;
int cst(int z,const Costs& c){
    int w=0;for(int i=0;i<4;i++)if(z&(1<<i))w+=c[i];return w;
}
vector<Vec> flags4(){
    map<Vec,Vec> unique;
    Vec a;
    auto build=[&](auto &recur,U space)->void{
        if(a.size()==4){
            Vec e;U s=1;
            for(int v:a){s|=shiftset(s,v);e.push_back(int(s));}
            unique[e]=a;return;
        }
        for(int v=1;v<16;v++)if(!(space>>v&1)){
            a.push_back(v);
            recur(recur,space|shiftset(space,v));
            a.pop_back();
        }
    };
    build(build,U(1));
    vector<Vec> ans;
    for(auto& q:unique)ans.push_back(q.second);
    assert(ans.size()==315);return ans;
}
void verify4(const Costs &c){
    // For each independent flag, the accepted prefix counts are unchanged
    // under an invertible lower triangular recombination of the answers.
    vector<Vec> flags=flags4();
    using A=array<int,16>;
    vector<unsigned> key(65536);
    vector<A> cost(3*5*9*17);
    vector<int> known(cost.size());
    for(unsigned m=0;m<65536;m++){
        unsigned Z=m;
        int k4=pop(Z);Z=(Z|Z>>1)&0x5555;
        int k3=pop(Z);Z=(Z|Z>>2)&0x1111;
        int k2=pop(Z);Z=(Z|Z>>4)&0x0101;
        int k1=pop(Z);
        unsigned id=((k1*5+k2)*9+k3)*17+k4;key[m]=id;
        if(!known[id]){
            known[id]=1;
            int k[]={k1,k2,k3,k4};Vec v{0};
            for(int i=0;i<4;i++){
                int n=v.size();
                for(int j=0;j<n;j++)v.push_back(v[j]+c[i]);
                sort(v.begin(),v.end());assert(k[i]<=int(v.size()));v.resize(k[i]);
            }
            copy(v.begin(),v.end(),cost[id].begin());
        }
    }
    Vec ord(16);iota(ord.begin(),ord.end(),0);
    stable_sort(ord.begin(),ord.end(),[&](int a,int b){return cst(a,c)<cst(b,c);});
    vector<int> good(65536);int total=0;
    for(auto& F:flags){
        int pos[16],w[16];
        for(int i=0;i<16;i++){
            int y=0;
            for(int b:F)y=2*y+(pop(b&ord[i])&1);
            pos[i]=1<<y;w[i]=cst(ord[i],c);
        }
        for(unsigned m=0;m<65536;m++){
            if(m){int b=__builtin_ctz(m);good[m]=good[m&(m-1)]|pos[b];}
            auto& lower=cost[key[good[m]]];int i=0;
            for(unsigned x=m;x;x&=x-1,i++)assert(lower[i]<=w[__builtin_ctz(x)]);
            total++;
        }
    }
    cout<<"flags";
    for(int b:c)cout<<" "<<b;
    cout<<" "<<total<<" OK\n";
}
int main(int argc,char**argv){
    if(argc!=2)throw runtime_error("flatcheck profiles.txt");
    ofstream out(argv[1]);if(!out)return 1;
    for(int r=1;r<=6;r++)pairs(r,out);
    for(Costs c:{Costs{1,1,1,1},Costs{7,4,3,1},Costs{5,5,1,0},Costs{8,4,2,1}})
        verify4(c);
    return 0;
}
