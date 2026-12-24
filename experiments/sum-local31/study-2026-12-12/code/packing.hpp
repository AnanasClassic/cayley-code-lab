#pragma once
#include "allocation.hpp"
#include <numeric>
#include <set>
#include <tuple>
#include <cassert>
namespace ac {
using Vec=__uint128_t;
inline int bitof(Vec a) { // precondition: a!=0
    return uint64_t(a)?__builtin_ctzll(uint64_t(a)):64+__builtin_ctzll(uint64_t(a>>64));
}
inline Vec unit(int a){return Vec(1)<<a;}
struct Basis {
    Vec col[128]{},coef[128]{};
    int rank=0;
    bool insert(Vec a) {
        Vec v=rank==128?0:unit(rank);
        while(a){
            int p=bitof(a);
            if(!col[p]){col[p]=a;coef[p]=v;rank++;return true;}
            a^=col[p];v^=coef[p];
        }
        return false;
    }
    bool express(Vec a,Vec &v) const{
        v=0;
        while(a){
            int p=bitof(a);if(!col[p])return false;
            a^=col[p];v^=coef[p];
        }
        return true;
    }
};
using Sets=vector<vector<int>>;
struct Cut{
    // At most b*c copies outside a flat of rank t.
    int t,c;
    bool operator<(const Cut&x)const{return tie(t,c)<tie(x.t,x.c);}
    bool violated(const Plan&p)const{
        int excess=-p.b*c;for(auto u:p.items)excess+=max(0,u.s-t);return excess>0;
    }
};
struct Packing{
    vector<Vec> g;int n,k;
    vector<int> load;
    int aug=0,fail=0,calls=0;
    set<Cut> cuts;
    Packing(vector<Vec> a,int K):g(move(a)),n(g.size()),k(K),load(n){
        Basis e;for(auto v:g)e.insert(v);
        if(k<1||k>128||e.rank!=k)throw runtime_error("invalid binary representation");
    }
    Basis basis(const vector<int>&t)const{
        Basis e;
        for(int x:t)if(!e.insert(g[x]))throw logic_error("dependent set");
        return e;
    }
    void validate(const Plan&p,const Sets &A)const{
        if(A.size()!=p.items.size())throw logic_error("number of sets");
        vector<int>d(n);
        for(int i=0;i<int(A.size());i++){
            auto u=p.items[i];
            if(basis(A[i]).rank!=u.s||u.s<1||u.s>k||u.q<1||u.q>u.s+1)throw logic_error("profile");
            for(int x:A[i])if(++d[x]>p.b)throw logic_error("overload");
        }
        if(d!=load)throw logic_error("load");
    }
    // A shortest sequence of exchanges augments the requested set by one.
    // The failed BFS returns a rank inequality that certifies infeasibility.
    bool augment(const Plan&p,Sets&A,int target){
        vector<Basis> spans;
        vector<vector<pair<int,int>>> membership(n);
        for(int i=0;i<=target;i++){
            spans.push_back(basis(A[i]));
            for(int j=0;j<int(A[i].size());j++)membership[A[i][j]].emplace_back(i,j);
        }
        vector<int> prev(n,-2),used_set(n,-1),pos(n,-1),queue;
        for(int x=0;x<n;x++){
            Vec u;
            if(!spans[target].express(g[x],u)){queue.push_back(x);prev[x]=-1;}
        }
        for(int j=0;j<int(queue.size());j++){
            int x=queue[j];
            if(load[x]<p.b){
                load[x]++;
                while(prev[x]!=-1){
                    int &old=A[used_set[x]][pos[x]];
                    if(old!=prev[x])throw logic_error("overlapping exchange");
                    old=x;x=prev[x];
                }
                A[target].push_back(x);
                for(int i=0;i<=target;i++)basis(A[i]); // internal invariant, including repeated sets on a path
                ++aug;return true;
            }
            for(auto [i,z]:membership[x])for(int y=0;y<n;y++)if(prev[y]==-2){
                Vec u;
                if(!spans[i].express(g[y],u)||(u&unit(z))){
                    prev[y]=x;used_set[y]=i;pos[y]=z;queue.push_back(y);
                }
            }
        }
        Basis base;
        for(int x=0;x<n;x++)if(prev[x]==-2)base.insert(g[x]);
        Cut cut{base.rank,int(queue.size())};
        if(!cut.violated(p))throw logic_error("no separation on failed augmentation");
        cuts.insert(cut);fail++;return false;
    }
    bool pack(const Plan&p,Sets&A){
        ++calls;
        for(Cut cut:cuts)if(cut.violated(p))return false;
        int m=p.items.size();
        A.clear();A.resize(m);fill(load.begin(),load.end(),0);
        vector<int> priority(n);iota(priority.begin(),priority.end(),0);
        for(int i=0;i<m;i++){
            stable_sort(priority.begin(),priority.end(),[&](int a,int b){return load[a]<load[b];});
            int need=p.items[i].s;Basis z;
            for(int x:priority){
                if(z.rank==need||load[x]==p.b)break;
                if(z.insert(g[x])){A[i].push_back(x);load[x]++;}
            }
            while(int(A[i].size())<need)if(!augment(p,A,i))return false;
        }
        validate(p,A);
        return true;
    }
};
} // namespace ac
