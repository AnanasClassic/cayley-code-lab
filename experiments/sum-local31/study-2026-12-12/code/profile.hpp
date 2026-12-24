#pragma once
#include "packing.hpp"
#include <functional>
#include <map>
namespace ac {
struct Design:Alloc {
    Packing &mat;
    Plan best; Sets sets;
    long long visits=0;
    function<void()> watchdog;
    Design(Packing &p,int W_,function<void()> tick):Alloc(p.n,p.k,W_),mat(p),watchdog(tick){}
    bool improve(Plan p){
        if(p.cost>=best.cost||p.b<1)return false;
        int q=0;I sum=0;
        for(auto u:p.items){q+=u.q;sum=clamp_cost(Wide(sum)+u.cost);}
        if(q<p.b*W+1 && !(p.items.size()==1 && p.items[0].s==k&&p.items[0].q==k+1))throw logic_error("incomplete cover");
        if(sum!=p.cost)throw logic_error("cost");
        sort(p.items.begin(),p.items.end(),[](auto u,auto v){return tie(u.s,u.q)>tie(v.s,v.q);});
        Sets trial;
        if(!mat.pack(p,trial))return false;
        sets=move(trial);best=move(p);return true;
    }
    void initial(){
        if(W<0||W>n)throw runtime_error("invalid cap");
        int q=min(k,W)+1;
        improve({1,{{k,q,C[k][q]}},C[k][q]});
    }
    // A code of small support may have fewer than floor(nb/k) full sets.
    // Failed packings give valid upper bounds on their count.
    void fullsets(bool equal,int B){
        for(int b=1;b<=B;b++){
            if((b&15)==0)watchdog();
            int a=b*n/k,Q=b*W+1;
            for(;;){
                for(auto f:mat.cuts)if(f.t<k)a=min(a,b*f.c/(k-f.t));
                if(!a||Q>a*k)break;
                int lo=Q/a,hi=(Q+a-1)/a,x=equal?a:Q%a;
                I c=clamp_cost(Wide(x)*C[k][hi]+Wide(a-x)*C[k][lo]);
                if(c>=best.cost)break;
                Plan p{b,{},c};
                for(int t=0;t<a;t++){
                    int q=t<x?hi:lo;if(q>0)p.items.push_back({k,q,C[k][q]});
                }
                size_t old=mat.cuts.size();
                if(improve(move(p)))break;
                if(old==mat.cuts.size())throw logic_error("missing rank cut");
            }
        }
    }
    // Lexicographically largest disjoint independent sets, obtained by augmentations.
    // Optimise the depths on this specific profile by exact DP for both kernels.
    void separate(bool reduced){
        Plan input{1,{},0};
        for(int used=0;used<n;){
            int s=min(k,n-used);
            while(s){
                for(auto f:mat.cuts){
                    int free=f.c;
                    for(auto u:input.items)free-=max(0,u.s-f.t);
                    s=min(s,f.t+free);
                }
                if(s<=0)break;
                input.items.push_back({s,1,0});Sets trial;
                if(mat.pack(input,trial))break;
                input.items.pop_back();
                s--;watchdog();
            }
            if(s==0)break;
            used+=s;
        }
        int L=int(input.items.size()),Q=W+1;
        vector<vector<I>>dp(L+1,vector<I>(Q+1,inf));
        vector<vector<int>>ix(L+1,vector<int>(Q+1,-1));dp[0][0]=0;
        auto charge=[&](int s,int q)->I{return !q?0:(reduced?C[s][q]:C[k][k-s+q]);};
        for(int i=1;i<=L;i++){
            int s=input.items[i-1].s;
            for(int t=0;t<=Q;t++)for(int q=0;q<=min(t,s);q++){
                I v=dp[i-1][t-q]+charge(s,q);
                if(v<dp[i][t]){dp[i][t]=v;ix[i][t]=q;}
            }
        }
        if(dp[L][Q]>=best.cost)return;
        Plan p{1,{},dp[L][Q]};
        for(int t=Q,i=L;i>0;i--){
            int q=ix[i][t],s=input.items[i-1].s;t-=q;
            if(q)p.items.push_back({s,q,charge(s,q)});
        }
        if(!improve(move(p)))throw logic_error("subpacking");
    }
    // Joint numerical relaxation, then exact rank separation on failed profiles.
    void joint(int B){
        if(B<1||B>32)throw runtime_error("multiplicity cap 1..32");
        if(best.cost==0)return;
        const int Q=B*W+1,N=B*n;
        if(1LL*(Q+1)*(N+1)>45000000)throw runtime_error("DP size limit");
        vector<Item> options;
        for(int q=1;q<=min(Q,k);q++)for(int s=k;s>=q && C[s][q]<best.cost;s--)
                options.push_back({s,q,C[s][q]});
        const int stride=N+1;
        vector<I>dp((Q+1)*stride,inf);vector<int>parent(dp.size(),-1);
        fill(dp.begin(),dp.begin()+stride,0);
        // Only cells with a continuation to some (bW+1,bn) are required.
        for(int t=1;t<=Q;t++){
            watchdog();
            I* dst=dp.data()+t*stride;int* id=parent.data()+t*stride;
            int last=N-(Q-t);
            for(int j=0;j<int(options.size());j++){
                Item u=options[j];if(u.q>t)break;
                I* src=dst-u.q*stride;
                for(int z=t-u.q+u.s;z<=last;z++){
                    I v=src[z-u.s]+u.cost;
                    if(v<dst[z]){dst[z]=v;id[z]=j;}
                }
            }
        }
        vector<pair<I,int>> frontier;
        for(int b=1;b<=B;b++)frontier.push_back({dp[(b*W+1)*stride+b*n],b});
        sort(frontier.begin(),frontier.end());
        for(auto [bound,b]:frontier){
            if(bound>=best.cost)break;
            int Qb=b*W+1,Nb=b*n,t=Qb,z=Nb;
            Plan p{b,{},bound};
            while(t>0){
                auto u=options.at(parent[t*stride+z]);
                p.items.push_back(u);t-=u.q;z-=u.s;
            }
            if(improve(p))continue;
            // Allocate sets in nonincreasing size. A rank cut with flat rank r and
            // c columns outside implies prefixSum(i)<=i*r+b*c for every i.
            // New cuts are shared between the branches, and between values of b.
            p.items.clear();p.cost=0;
            map<tuple<int,int,int,int,int,int>,I>cost_seen;
            function<void(int,int,int,int)> search=[&](int t,int z,int smax,int qmax){
                if(p.cost+dp[t*stride+z]>=best.cost)return;
                if((++visits&127)==0)watchdog();
                if(!t){improve(p);return;}
                auto key=make_tuple(t,z,smax,qmax,int(p.items.size()),int(mat.cuts.size()));
                auto it=cost_seen.find(key);
                if(it!=cost_seen.end()&&it->second<=p.cost)return;
                if(cost_seen.size()<300000)cost_seen[key]=p.cost;
                vector<pair<I,int>> next;
                for(int j=0;j<int(options.size());j++){
                    auto u=options[j];
                    if(u.q>t)break;
                    if(u.s>min(smax,z)||(u.s==smax && u.q>qmax))continue;
                    I v=p.cost+u.cost;
                    if(v>=best.cost)continue;
                    I lb=dp[(t-u.q)*stride+z-u.s];
                    if(v+lb<best.cost)next.push_back({v+lb,j});
                }
                sort(next.begin(),next.end());
                for(auto [lb,j]:next){
                    if(lb>=best.cost)break;
                    auto u=options[j];p.items.push_back(u);p.cost+=u.cost;
                    bool allowed=true;
                    for(auto cut:mat.cuts)if(cut.violated(p)){allowed=false;break;}
                    if(allowed)search(t-u.q,z-u.s,u.s,u.q);
                    p.items.pop_back();p.cost-=u.cost;
                }
            };
            search(Qb,Nb,k,k);
        }
    }
    void run(string method,int B){
        initial();
        if(method=="bz")separate(false);
        else if(method=="reduced")separate(true);
        else if(method=="same")fullsets(true,k);
        else if(method=="balanced")fullsets(false,k);
        else if(method=="single")joint(1);
        else if(method=="mix"){fullsets(false,k);joint(1);}
        else if(method=="joint"){fullsets(false,k);joint(B);}
        else if(method=="limited")joint(B);
        else throw runtime_error("unknown method");
        if(best.cost>=inf)throw runtime_error("cost exceeds 4e18 term limit");
        watchdog();
    }
};
} // namespace ac
