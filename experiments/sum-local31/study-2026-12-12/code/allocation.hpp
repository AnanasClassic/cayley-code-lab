#pragma once
// Costs count generated nonzero words with multiplicity within a list,
// before comparing their Hamming weight to a cutoff.
#include <vector>
#include <cstdint>
#include <algorithm>
#include <limits>
#include <stdexcept>
#include <string>
#include <sstream>
#include <iostream>
using namespace std;
namespace ac {
using I=int64_t;
using Wide=__int128_t;
constexpr I inf=4000000000000000000LL;
struct Item {int s,q;I cost;};
struct Plan {
    int b=0;
    vector<Item> items;
    I cost=inf;
    string show()const{
        ostringstream s;s<<b;for(auto u:items)s<<":"<<u.s<<","<<u.q;
        return s.str();
    }
};
inline I clamp_cost(Wide a){return a>=inf?inf:I(a);}
struct Alloc {
    int n,k,W;vector<vector<I>> C;
    Alloc(int n_,int k_,int W_):n(n_),k(k_),W(W_),C(k+1,vector<I>(k+2,inf)){
        if(k<1||k>n||k>256||W<0||W>n)throw runtime_error("unhandled allocation size");
        for(int s=1;s<=k;s++){
            C[s][0]=0;
            if(k-s>61)continue;
            Wide a=Wide(1)<<(k-s);I b=clamp_cost(a-1);
            C[s][1]=b;
            for(int q=2;q<=s+1&&b<inf;q++){
                a=a*(s+2-q)/(q-1);
                C[s][q]=b=clamp_cost(b+a);
            }
        }
    }
    // Uniform and uneven depths, all information sets full.
    Plan full(bool same,int maxb=-1)const{
        Plan best;
        if(maxb<0)maxb=k;
        for(int b=1;b<=maxb;b++){
            int a=b*n/k,Q=b*W+1;
            if(Q>a*k)continue;
            int lo=Q/a,hi=(Q+a-1)/a,x=same?a:Q%a;
            I c=clamp_cost(Wide(x)*C[k][hi]+Wide(a-x)*C[k][lo]);
            if(c<best.cost){
                best={b,{},c};
                for(int t=0;t<a;t++){
                    int q=t<x?hi:lo;if(q>0)best.items.push_back({k,q,C[k][q]});
                }
            }
        }
        return best;
    }
    Plan disjoint(bool reduced)const{
        int Q=W+1,delta=n%k;
        Plan best;
        for(int q=0;q<=(delta?min(delta,Q):0);q++){
            int a=n/k,lo=(Q-q)/a,x=(Q-q)%a;
            if(lo+(x>0)>k)continue;
            I extra=q?(reduced?C[delta][q]:C[k][k-delta+q]):0;
            I c=clamp_cost(Wide(x)*C[k][lo+1]+Wide(a-x)*C[k][lo]+extra);
            if(c<best.cost){
                best={1,{},c};
                for(int t=0;t<a;t++){
                    int u=lo+(t<x);if(u>0)best.items.push_back({k,u,C[k][u]});
                }
                if(q)best.items.push_back({delta,q,extra});
            }
        }
        return best;
    }
    // All independent sets of arbitrary sizes with maximum repetition b.
    // The rank feasibility test is external. This is the exact numerical
    // relaxation over (s_i,q_i); it never assumes binary uniform matroids.
    Plan optimize(int bmax,int bmin=1,I cutoff=inf)const{
        int Q=bmax*W+1,N=bmax*n;
        vector<Item> options;
        for(int q=1;q<=min(k,Q);q++)
            for(int s=k;s>=q&&C[s][q]<cutoff;s--)options.push_back({s,q,C[s][q]});
        vector<vector<I>> cost(Q+1,vector<I>(N+1,inf));
        vector<vector<int>> parent(Q+1,vector<int>(N+1,-1));
        fill(cost[0].begin(),cost[0].end(),0);
        // F[q][n] minimum for total guarantee q with capacity at most n.
        for(int t=1;t<=Q;t++){
            auto* dst=cost[t].data();auto* id=parent[t].data();
            for(int j=0;j<int(options.size());j++){
                auto u=options[j];if(u.q>t)break;
                const auto* src=cost[t-u.q].data();
                for(int z=max(u.s,t-u.q+u.s);z<=N;z++){
                    I value=src[z-u.s]+u.cost;
                    if(value<dst[z]){dst[z]=value;id[z]=j;}
                }
            }
        }
        Plan best;
        for(int b=bmin;b<=bmax;b++){
            int t=b*W+1,z=b*n;
            if(cost[t][z]>=best.cost)continue;
            best={b,{},cost[t][z]};
            while(t){
                auto u=options.at(parent[t][z]);best.items.push_back(u);z-=u.s;t-=u.q;
            }
        }
        return best;
    }
};
}
