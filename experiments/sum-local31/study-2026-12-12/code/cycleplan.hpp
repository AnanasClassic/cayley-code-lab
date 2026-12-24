#pragma once
#include "bands.hpp"
namespace proj::band {
// A necessary condition for a word of weight <=W after exhausting other
// projections. Relative to the selected U, every previous V requires
// at least t+a[V]-W selected positions from U intersect V. Combine two
// of these bounds if the intersections can be made a prefix and suffix.
struct Rule {
    int i=-1,j=-1;
    int pre=0,post=0;
    int need=0,back=0;
    vector<int> perm;
    double fraction=1.;
    bool active=false;
    Bounds bounds(int m,int t)const{
        Bounds w(m,t);
        w.atleast(pre,need);w.atmost(m-post,t-back);
        w.normalize();return w;
    }
};
inline Rule restrict_layer(const Frame&f,int active,int t,int W,const vector<int>&level){
    Rule win;
    auto&u=f.units[active].reg;
    int m=u.m;
    struct Side{int idx,limit,count;Word mask;};
    vector<Side> sides;
    for(int i=0;i<int(level.size());i++)if(i!=active&&level[i]+t>W){
        Word h{};for(int a:f.units[i].reg.pos)toggle(h,a);
        int sz=0;for(int a:u.pos)sz+=has(h,a);
        if(t+level[i]-W>max(0,t-m+sz))sides.push_back({i,t+level[i]-W,sz,h});
    }
    if(sides.empty())return win;
    // At most eight useful constraints are tried. This affects speed only.
    sort(sides.begin(),sides.end(),[m,t](auto&a,auto&b){
        auto score=[m,t](auto&x){return x.limit*m-x.count*t;};
        return score(a)>score(b)||(score(a)==score(b)&&a.idx<b.idx);
    });
    if(sides.size()>8)sides.resize(8);
    auto eval=[&](Side&a,const Side&b){
        Rule h;h.i=a.idx;h.j=b.idx;h.pre=a.count;h.post=b.count;h.need=a.limit;h.back=b.limit;
        // Exact count of rejected supports under the uniform layer.
        // If they intersect the two sets must cover the entire projection.
        int x=a.count,y=b.count;
        if(y){
            int common=0;
            for(int j:u.pos)common+=has(a.mask,j)&&has(b.mask,j);
            if(common!=max(0,x+y-m))return;
        }
        double n=0.;
        auto C=[](int s,int j){return j<0||s<j?0.:proj::cost::C(s,j);};
        for(int left=a.limit;left<=min(x,t);left++){
            if(!y){n+=C(x,left)*C(m-x,t-left);continue;}
            if(x+y<=m){
                for(int right=b.limit;right<=min(t-left,y);right++)
                    n+=C(x,left)*C(y,right)*C(m-x-y,t-left-right);
            }else{
                for(int first=0;first<=min({m-y,left,t-b.limit});first++)
                    n+=C(m-y,first)*C(x+y-m,left-first)*C(m-x,t-left);
            }
        }
        h.fraction=n/C(m,t);
        if(h.fraction>=win.fraction-1e-10)return;
        // Prefix-only, then intersection or uncovered middle, then suffix-only.
        h.perm.resize(m);iota(h.perm.begin(),h.perm.end(),0);
        auto part=[&](int k){int j=u.pos[k];return 1-int(has(a.mask,j))+int(has(b.mask,j));};
        stable_sort(h.perm.begin(),h.perm.end(),[&](int i,int j){return part(i)<part(j);});
        for(int i=0;i<m;i++){
            int p=u.pos[h.perm[i]];
            if(has(a.mask,p)!=(i<x)||has(b.mask,p)!=(i>=m-y))throw logic_error("layer order");
        }
        h.active=true;win=std::move(h);
    };
    for(int i=0;i<int(sides.size());i++){
        eval(sides[i],Side{-1,0,0,{}});
        for(int j=0;j<i;j++)eval(sides[i],sides[j]);
    }
    return win;
}
inline Region reorder(const Region&u,const vector<int>&v){
    Region z=u;
    if(v.empty())return z;
    for(int j=0;j<u.m;j++){z.pos[j]=u.pos[v[j]];z.elt[j]=u.elt[v[j]];}
    return z;
}
// Parallel columns of ell cyclic blocks. The zero-based position of the
// j-th one must lie in a column h satisfying (h+1)W >= j*z.
inline Bounds prefix(int m,int t,int ell,int z,int W){
    Bounds w(m,t);
    for(int j=1;j<=t;j++)w.a[j-1]=max(j-1,((j*z-1)/W)*ell);
    w.normalize();return w;
}
struct Stairs{
    Frame root;
    int stride=1,period=0;
    double value=none;
    bool valid()const{return period>0&&!root.units.empty();}
    void header()const{cout<<"BA "<<period<<" "<<stride<<"\n";}
};
inline double stairs_cost(int m,int bits,int extra,int ell,int z,int W,int D,bool even=false){
    int q=((m+ell-1)/ell)*W/z+1;
    if(q>17||q>m+1||q<1||bits<0||bits>MAXC||extra>MAXTAIL)return none;
    double a=4500.;
    for(int t=q-1;t>=0;t--){
        if(even&&(t&1))continue;
        Cut c(prefix(m,t,ell,z,W));a+=c.bill(bits-int(even),extra,D);
        if(a>=none)return none;
    }
    return a;
}
inline Stairs staircase(Planner&p,int z,bool sys=false){
    Stairs winner;
    if(!z||!p.W)return winner;
    int ell=p.n/z;
    int low=max({p.k-4,p.n-128,3}),high=min({p.n,p.k+MAXC,MAXPOS});
    vector<pair<double,int>> menu;
    for(int m=low;m<=high;m++){
        // Always include the information-set size and full time slices.
        if(sys){
            if(m==p.k&&((m+ell-1)/ell)*p.W/z<=min(16,m))menu.push_back({1.,m});
            continue;
        }
        if(m%ell&&m!=p.k&&m!=high)continue;
        double v=stairs_cost(m,max(0,m-p.k),max(0,p.k-m),ell,z,p.W,1+(p.n-m>64));
        if(v<none)menu.push_back({v,m});
    }
    sort(menu.begin(),menu.end());
    for(auto h:menu){
        if(h.first>winner.value*1.03)break;
        int m=h.second;
        for(int attempt=0;attempt<(sys?96:7);attempt++){
            int d=1;
            if(attempt)do d=1+p.rng()%(z-1);while(std::gcd(d,z)!=1);
            vector<int>ids;
            vector<int>offset(ell),order(ell);
            iota(order.begin(),order.end(),0);
            for(auto&v:offset)v=attempt?p.rng()%z:0;
            for(int b=0;b*ell<m;b++){
                if(attempt)shuffle(order.begin(),order.end(),p.rng);
                for(int i:order)if(int(ids.size())<m)ids.push_back(z*i+(offset[i]+d*b)%z);
            }
            Basis a;for(int j:ids)a.insert(p.mat.g[j]);
            if(sys&&a.rank!=p.k)continue;
            if(p.k-a.rank>MAXTAIL||m-a.rank>MAXC)continue;
            Region v(p.mat.g,p.k,ids);
            if(attempt&&v.tail>0&&m>=p.k&&attempt<6)continue;
            int b=(m+ell-1)/ell,q=b*p.W/z+1;
            if(v.even&&(q&1))q++;
            if(q>m+1)continue;
            double actual=sys?1.:stairs_cost(m,v.c,v.tail,ell,z,p.W,1+(p.n-m>64),v.even);
            if(actual<winner.value){
                Stairs r;r.period=z;r.stride=d;
                r.root.b=b;r.root.e=int(v.even);r.root.special=5;
                r.root.units.push_back({std::move(v),q});
                r.value=r.root.cost=actual;
                winner=std::move(r);
            }
            if(actual<=h.first*1.01)break;
        }
        p.tick();
    }
    return winner;
}
} // namespace proj::band
