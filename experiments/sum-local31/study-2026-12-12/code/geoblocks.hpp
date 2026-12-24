#pragma once
#include "projective.hpp"
#include "mixlaw.hpp"
#include <set>
#include <functional>
// Components of the represented binary matroid, truncated at small circuits.
// Representatives 1..n are distinct nonzero columns of the generator.
struct GeoBlocks:LocalStructure {
    static constexpr int Q=1<<MaxP;
    using Set=uint32_t;
    struct Part {
        int p=0,n=0,type=0;
        vector<int> members,weights;
        array<int,MaxP+1> covered{};
        // A set bit v denotes a physical linear form in the chosen span.
        array<vector<Set>,MaxP+1> winners;
        array<double,MaxP+1> score{};
    };
    vector<Part> parts;
    vector<mixlaw::Type> kinds;
    int triangle=0,quad=0,extra=0,ignored=0,covered=0,real=0,skip=0;
    vector<col> columns;
    struct Forest {
        vector<int> par;
        explicit Forest(int n):par(n+1){iota(par.begin(),par.end(),0);}
        int root(int i){
            while(par[i]!=i){par[i]=par[par[i]];i=par[i];}
            return i;
        }
        void join(int i,int j){i=root(i);j=root(j);if(i!=j)par[max(i,j)]=min(i,j);}
        vector<vector<int>> split(const vector<int>&E){
            vector<vector<int>> T(par.size());
            for(int i:E)T[root(i)].push_back(i);
            return T;
        }
    };
    bool describe(const vector<int>&E,const int*mult){
        if(E.size()>=Q)return false;
        array<col,Q> space{};int m=1;
        Part u;
        for(int i:E){
            int j=1;while(j<m&&space[j]!=columns[i])j++;
            if(j==m){
                if(m==Q)return false;
                for(int v=0;v<m;v++)space[v+m]=sum(space[v],columns[i]);
                m+=m;u.p++;
            }
            mask[i]=j;u.n+=mult[i];
        }
        u.members=E;int idx=int(parts.size());
        for(int x:E)component[x]=idx;
        dims+=u.p;nontrivial+=u.p>1;
        if(u.n>u.p)covered+=u.n;
        for(int t=1;t<m;t++){
            int h=0;
            for(int x:E)if(pop(t&mask[x])&1)h+=mult[x];
            u.weights.push_back(h);
        }
        parts.push_back(std::move(u));
        return true;
    }
    void construct(const vector<col>& a,const int*mult,const vector<vector<int>>& extra_checks,int order=6){
        int n=int(a.size())-1;columns=a;mask.resize(n+1);component.assign(n+1,-1);
        vector<U> key(n+1);Forest tri(n);
        int cap=128;while(cap<4*n)cap<<=1;
        vector<int> heads(cap,-1),next(n+1,-1);
        for(int i=1;i<=n;i++){
            U z=0;
            for(int t=0;t<8;t++){
                U w=a[i][t];while(w){int u=__builtin_ctzll(w);z^=mix(t*64+u);w&=w-1;}
            }
            key[i]=z;next[i]=heads[z&(cap-1)];heads[z&(cap-1)]=i;real+=mult[i];
        }
        if(order>=3){
            for(int i=1;i<=n;i++)for(int j=i+1;j<=n;j++){
                U z=key[i]^key[j];
                for(int t=heads[z&(cap-1)];t>j;t=next[t]){
                    if(key[t]!=z||sum(a[i],a[j])!=a[t])continue;
                    tri.join(i,j);tri.join(i,t);triangle++;break;
                }
            }
        }
        auto four=tri;
        if(order>=4){
            // Distinct pairs with equal sum are disjoint. A single stored
            // representative of each sum suffices for connected components.
            cap=128;while(cap<2*bin(n))cap<<=1;
            heads.assign(cap,-1);
            struct Pair{int i,j,next;};
            vector<Pair> rec;rec.reserve(bin(n));
            for(int i=1;i<=n;i++)for(int j=i+1;j<=n;j++){
                U z=key[i]^key[j];int&hd=heads[z&(cap-1)];
                int t=hd;
                for(;t>=0;t=rec[t].next){
                    auto &v=rec[t];
                    if((key[v.i]^key[v.j])!=z||sum(a[v.i],a[v.j])!=sum(a[i],a[j]))continue;
                    four.join(i,j);four.join(i,v.i);four.join(i,v.j);quad++;break;
                }
                if(t<0){int k=rec.size();rec.push_back({i,j,hd});hd=k;}
            }
        }
        auto more=four;
        if(order>=5)for(auto &h:extra_checks){
            if(h.size()<5||int(h.size())>min(order,MaxP+1))continue;
            // Each proposed relation is rechecked on exact generator columns.
            array<col,Q> words{};int m=1;bool ok=true;col s{};
            for(int x:h)s=sum(s,a.at(x));
            if(s!=col{})throw logic_error("inconsistent short relation");
            for(size_t j=0;j+1<h.size()&&ok;j++){
                auto&u=a[h[j]];
                for(int v=0;v<m;v++)if(words[v]==u)ok=false;
                if(!ok||m==Q){ok=false;break;}
                for(int v=0;v<m;v++)words[v+m]=sum(words[v],u);
                m+=m;
            }
            if(!ok){ignored++;continue;}
            for(int x:h)more.join(h[0],x);
            extra++;
        }
        vector<int> whole(n);iota(whole.begin(),whole.end(),1);
        for(auto&E:more.split(whole))if(!E.empty()&&!describe(E,mult)){
            skip+=int(E.size());
            for(auto&F:four.split(E))if(!F.empty()&&!describe(F,mult)){
                for(auto&G:tri.split(F))if(!G.empty()&&!describe(G,mult)){
                    bad+=int(G.size());
                    for(int i:G)if(!describe(vector<int>{i},mult))throw logic_error("singleton");
                }
            }
        }
        for(int i=1;i<=n;i++)if(component[i]<0||!mask[i])throw logic_error("incomplete partition");
    }
    static Set extend(Set A,int c){
        Set w=A;
        while(w){
            int t=__builtin_ctz(w);w&=w-1;A|=Set(1)<<(t^c);
        }
        return A;
    }
    static bool in(Set A,int c){return (A>>c)&1u;}
    int type(int x)const{return parts[component[x]].type;}
    // For every measurement rank enumerate the spans generated by actual
    // columns. At temperature zero choose maximum forced support, otherwise
    // maximize the log partition function on the residual zero set.
    void flats(Part&u,const int*mult,double tilt){
        int m=1<<u.p;array<set<Set>,MaxP+1> F;
        F[0].insert(1);
        for(int j=0;j<=u.p;j++){
            u.score[j]=-1.e100;
            for(Set A:F[j]){
                int cov=0;
                for(int x:u.members){
                    int c=mask[x];
                    if(in(A,c))cov+=mult[x];
                    else if(j<u.p)F[j+1].insert(extend(A,c));
                }
                u.covered[j]=max(u.covered[j],cov);
                double q=cov;
                if(tilt>0.){
                    double z=1.;
                    for(int w=1;w<m;w++){
                        bool yes=true;
                        for(Set X=A;X;X&=X-1)if(pop(w&__builtin_ctz(X))&1){yes=false;break;}
                        if(yes)z+=exp2(-tilt*u.weights[w-1]);
                    }
                    q=log2(z);
                }
                if(q>u.score[j]+1.e-11){u.winners[j].clear();u.score[j]=q;}
                if(q>=u.score[j]-1.e-11)u.winners[j].push_back(A);
            }
            if(u.winners[j].empty())throw logic_error("missing local span");
        }
        if(u.covered[u.p]!=u.n||u.covered[0]!=0)throw logic_error("wrong local rank");
    }
    void profile(const int*mult,double tilt){
        map<vector<int>,vector<int>> by;
        for(int i=0;i<int(parts.size());i++){
            Part&u=parts[i];flats(u,mult,tilt);
            vector<int> key=u.weights;sort(key.begin(),key.end());
            key.insert(key.begin(),u.p);
            key.insert(key.end(),u.covered.begin(),u.covered.end());
            for(int j=0;j<=u.p;j++)key.push_back(int(round(u.score[j]*1.e6)));
            by[key].push_back(i);
        }
        for(auto& kv:by){
            auto&group=kv.second;
            for(int v:group)parts[v].type=per.size();
            auto&t=parts[group.front()];auto W=t.weights;sort(W.begin(),W.end());
            kinds.emplace_back(t.p,t.n,double(group.size()),std::move(W));
            per.push_back(group);
        }
    }
    // Exact allocation when tilt is zero. Ties prefer fewer partial blocks.
    vector<int> ranks;
    double dpvalue=0.;
    int forced=0,splits=0;
    void allocation(int k){
        struct Value{double cost=-1.e100;int cut=0;};
        vector<Value> prev(k+1),next(k+1);
        prev[0]={0.,0};
        vector<vector<unsigned char>> take;
        for(auto&u:parts){
            take.emplace_back(k+1,255);
            fill(next.begin(),next.end(),Value{});
            for(int i=0;i<=k;i++)if(prev[i].cost>=-.5){
                for(int j=0;j<=min(u.p,k-i);j++){
                    Value a={prev[i].cost+u.score[j],prev[i].cut+int(j&&j!=u.p)};
                    auto&b=next[i+j];
                    if(a.cost>b.cost+1.e-9||(abs(a.cost-b.cost)<=1.e-9&&a.cut<b.cut)){
                        b=a;take.back()[i+j]=j;
                    }
                }
            }
            prev.swap(next);
        }
        if(prev[k].cost<0)throw logic_error("empty allocation");
        dpvalue=prev[k].cost;splits=prev[k].cut;ranks.resize(parts.size());
        for(int i=int(parts.size())-1;i>=0;i--){
            int j=take[i][k];auto&u=parts[i];
            if(j>u.p||j>k)throw logic_error("invalid trace");
            ranks[i]=j;forced+=u.covered[j];k-=j;
        }
        if(k)throw logic_error("unfinished trace");
    }
};
