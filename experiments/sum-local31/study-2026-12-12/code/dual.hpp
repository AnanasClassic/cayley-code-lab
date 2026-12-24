#pragma once
#include "profile.hpp"
// Integer dual lower bounds for the rank-constrained covering problem.
// For every line R q - D max(0,s-t) <= M C(s,q) on all usable list types,
// the completion of Q thresholds in A coordinates of rank excess has
// cost at least ceil((R Q - D A)/M). All arithmetic is integral.
namespace ac {
struct Line {
    Wide R=0,D=0,M=1;
    I lower(int q,int a)const{
        Wide v=R*q-D*a;
        return v>0?clamp_cost((v+M-1)/M):0;
    }
};
struct Hull {
    int t,c;
    vector<Line> lines;
    Hull(Cut cut,const vector<Item>& options):t(cut.t),c(cut.c){
        vector<Item> v;
        for(auto u:options){u.s=max(0,u.s-t);v.push_back(u);}
        sort(v.begin(),v.end(),[](auto a,auto b){
            if(a.s*b.q!=b.s*a.q)return a.s*b.q<b.s*a.q;
            return Wide(a.cost)*b.q<Wide(b.cost)*a.q;
        });
        vector<Item> curve;
        // Lower convex envelope of (s'/q, cost/q) with s'=max(0,s-t).
        auto slope=[](Item a,Item b){
            return Line{Wide(a.cost)*b.s-Wide(b.cost)*a.s,
                        Wide(a.cost)*b.q-Wide(b.cost)*a.q,
                        b.s*a.q-a.s*b.q};
        };
        for(auto x:v){
            if(!curve.empty()){
                auto a=curve.back();
                if(x.s*a.q==a.s*x.q||Wide(x.cost)*a.q>=Wide(a.cost)*x.q)continue;
            }
            while(curve.size()>1){
                auto a=curve[curve.size()-2],b=curve.back();
                auto f=slope(a,b),g=slope(b,x);
                if(f.D*g.M>g.D*f.M)break;
                curve.pop_back();
            }
            curve.push_back(x);
        }
        for(size_t j=1;j<curve.size();j++)lines.push_back(slope(curve[j-1],curve[j]));
        if(getenv("VALIDATE"))for(auto f:lines)for(auto u:v)
            if(f.R*u.q-f.D*u.s>f.M*u.cost)throw logic_error("dual line");
    }
    I bound(int q,int free)const{
        I lb=0;for(auto f:lines)lb=max(lb,f.lower(q,free));
        return lb;
    }
    I upper(int W,I best)const{
        I u=inf;
        for(auto f:lines){
            Wide d=f.R*W-f.D*c;
            if(d<=0)continue;
            Wide a=f.M*(best-1)-f.R;
            u=min(u,a<=0?0:clamp_cost(a/d));
        }
        return u;
    }
};
struct Global:Design {
    using Design::Design;
    I b_limit=0;
    int b_done=0;
    long long skip=0;
    vector<Item> options;
    vector<Hull> bounds;
    void prices(){
        options.clear();
        for(int s=k;s>0;s--){
            if(C[s][1]>=best.cost)break;
            for(int q=s;q>=1;q--)if(C[s][q]<best.cost)
                options.push_back({s,q,C[s][q]});
        }
        bounds.clear();
        for(auto cut:mat.cuts){
            if(cut.t==k)continue;
            bounds.emplace_back(cut,options);
            bounds.back().lines.push_back({k-cut.t,1,1});
        }
    }
    I upper(){
        if(!best.cost)return 0;
        I s=inf;
        for(auto&h:bounds)s=min(s,h.upper(W,best.cost));
        return s;
    }
    bool edge_case(){
        // If every known cut satisfies c >= W(k-t), the strongest equality
        // requires D = max{k-t : c = W(k-t)} units of cost. At b=k use
        // D sets of size k-1 and the other sets of size k, all with q=1.
        // Slack cuts cannot block this choice. A failed trial supplies a new cut.
        while(best.cost){
            int d=0;
            for(auto f:mat.cuts){
                if(f.c<W*(k-f.t))return false;
                if(f.c==W*(k-f.t))d=max(d,k-f.t);
            }
            if(best.cost<=d)return true;
            if(k==1&&d)throw logic_error("one-dimensional code");
            int m=k*W+1;
            if(k*m-d>k*n)throw logic_error("edge volume");
            Plan p{k,{},d};
            for(int j=0;j<m;j++)p.items.push_back(j<d?Item{k-1,1,1}:Item{k,1,0});
            if(improve(move(p)))return true;
            watchdog();
        }
        return true;
    }
    // Sort sizes from large to small, and q from large to small for tied sizes.
    // Rank cuts are learned lazily. Restart when the oracle returns a new cut.
    bool solve_for(int b){
        int Q=b*W+1,N=b*n;
        struct Candidate {I cost;int i;};
        auto less=[](auto x,auto y){return x.cost<y.cost||(x.cost==y.cost&&x.i<y.i);};
        vector<int> free;for(auto&h:bounds)free.push_back(h.c*b);
        auto estimate=[&](int t,int nexts){
            I lb=0;
            for(size_t j=0;j<bounds.size();j++){
                Hull &h=bounds[j];
                int z=free[j]-max(0,nexts-h.t);
                if(z<0)return inf;
                lb=max(lb,h.bound(t,z));
            }
            return lb;
        };
        if(estimate(Q,0)>=best.cost){skip++;return true;}
        vector<int> eligible;
        for(int i=0;i<int(options.size());i++){
            auto u=options[i];if(u.q>Q||u.s>N)continue;
            if(u.cost+estimate(Q-u.q,u.s)<best.cost)eligible.push_back(i);
        }
        if(eligible.empty()){skip++;return true;}
        // Predicate depends only on current prefix size, sum(s), remaining q
        // and the next admissible item, provided no rank cut is violated.
        map<tuple<int,int,int,int>,I> cache;
        Plan p{b,{},0};
        function<bool(int,int,int)> search=[&](int q,int z,int start){
            if((++visits&255)==0)watchdog();
            auto key=make_tuple(q,z,start,int(p.items.size()));
            auto it=cache.find(key);
            if(it!=cache.end()&&it->second<=p.cost)return true;
            if(cache.size()<120000)cache[key]=p.cost;
            vector<Candidate> branches;
            for(int i=start;i<int(eligible.size());i++){
                auto u=options[eligible[i]];
                if(u.q>q||u.s>z||p.cost+u.cost>=best.cost)continue;
                if(i==start&&q>0&&z<=0)break;

                I value=p.cost+u.cost+estimate(q-u.q,u.s);
                if(value<best.cost)branches.push_back({value,i});
            }
            sort(branches.begin(),branches.end(),less);
            for(auto a:branches){
                if(a.cost>=best.cost)break;
                auto u=options[eligible[a.i]];
                p.items.push_back(u);p.cost+=u.cost;
                bool ok=true;
                if(u.q==q)ok=improve(p);
                else{
                    for(size_t j=0;j<bounds.size();j++)free[j]-=max(0,u.s-bounds[j].t);
                    ok=search(q-u.q,z-u.s,a.i);
                    for(size_t j=0;j<bounds.size();j++)free[j]+=max(0,u.s-bounds[j].t);
                }
                p.items.pop_back();p.cost-=u.cost;
                if(!ok)return false;
            }
            return true;
        };
        return search(Q,N,0);
    }
    void global(int cap=0){
        initial();mat.cuts.insert({0,n});
        if(!cap){
            fullsets(false,k);
            if(edge_case())return;
        }
        if(best.cost==0)return;
        prices();
        if(cap<=0&&upper()>=inf)throw runtime_error("unbounded numerical profile");
        for(int b=1;;){
            watchdog();b_limit=cap?min<I>(cap,upper()):upper();
            if(b>b_limit)break;
            if(b>4096||b*W>3000)throw runtime_error("rank profile too large for exact search");
            I current=best.cost;
            bool ok=solve_for(b);
            if(ok)b_done=b++;
            if(best.cost==0)break;
            if(!ok||current!=best.cost)prices();
        }
        if(best.cost>=inf)throw runtime_error("cost exceeds 4e18 term limit");
        watchdog();
    }
};
} // namespace ac
