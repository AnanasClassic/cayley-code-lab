#pragma once
#include "budgetlaw.hpp"
#include <map>
#include <unordered_map>
#include <tuple>
// Recover complete binary simplex components from the column matroid.
// All exact equality tests use the full binary vector. The short label
// below is a linear index into the lists of possible equal sums.
struct LocalStructure{
    static constexpr int MaxP=5;
    using col=array<U,8>;
    using ids=array<int,MaxP>;
    struct Component{
        int p=0,c=0,type=0;
        vector<int> members;
    };
    vector<Component> parts;
    vector<int> component,mask;
    vector<vector<int>> per;
    vector<budgetlaw::Type> kinds;
    int dims=0,nontrivial=0,bad=0;
    static U mix(int x){
        U z=0xb6abff203c09f5b1ULL+0x9e3779b97f4a7c15ULL*(x+1);
        z=(z^(z>>30))*0xbf58476d1ce4e5b9ULL;
        z=(z^(z>>27))*0x94d049bb133111ebULL;
        return z^(z>>31);
    }
    static col sum(const col&a,const col&b){
        col u;for(int j=0;j<8;j++)u[j]=a[j]^b[j];
        return u;
    }
    void construct(const vector<col>& a,const int*mult){
        int n=int(a.size())-1;mask.resize(n+1);component.assign(n+1,-1);
        vector<int> parent(n+1);iota(parent.begin(),parent.end(),0);
        auto root=[&](int i){
            while(parent[i]!=i){parent[i]=parent[parent[i]];i=parent[i];}
            return i;
        };
        auto connect=[&](int i,int j){i=root(i);j=root(j);if(i!=j)parent[max(i,j)]=min(i,j);};
        // Chained hashing with exact sum checks. Collisions only affect work.
        int cap=128;while(cap<4*n)cap<<=1;
        vector<int> heads(cap,-1),next(n+1,-1);vector<U> key(n+1);
        for(int i=1;i<=n;i++){
            U z=0;
            for(int t=0;t<8;t++){
                U w=a[i][t];while(w){int u=__builtin_ctzll(w);z^=mix(t*64+u);w&=w-1;}
            }
            key[i]=z;next[i]=heads[z&(cap-1)];heads[z&(cap-1)]=i;
        }
        for(int i=1;i<=n;i++)for(int j=i+1;j<=n;j++){
            U z=key[i]^key[j];
            for(int t=heads[z&(cap-1)];t>j;t=next[t]){
                if(key[t]!=z||sum(a[i],a[j])!=a[t])continue;
                connect(i,j);connect(i,t);break;
            }
        }
        vector<vector<int>> temp(n+1);
        for(int i=1;i<=n;i++)temp[root(i)].push_back(i);
        auto add=[&](int d,const vector<int>& I){
            int id=parts.size();parts.push_back({d,mult[I[0]],0,I});
            for(int x:I)component[x]=id;
            dims+=d;nontrivial+=d>1;
        };
        for(auto& E:temp)if(!E.empty()){
            int u=E.size()+1,d=__builtin_ctz(unsigned(u)),count=1;
            bool ok=(1<<d)==u&&d<=MaxP;
            if(ok&&d>1){
                array<col,1<<MaxP> space{};
                for(int i:E){
                    if(mult[i]!=mult[E[0]]){ok=false;break;}
                    int j=1;while(j<count&&space[j]!=a[i])j++;
                    if(j==count){
                        if(count>=(1<<d)){ok=false;break;}
                        for(int v=0;v<count;v++)space[v+count]=sum(space[v],a[i]);
                        count+=count;
                    }
                    mask[i]=j;
                }
                if(count!=(1<<d))ok=false;
            }
            if(ok&&d>1)add(d,E);
            else{
                for(int i:E){mask[i]=1;add(1,vector<int>{i});}
                if(!ok)bad+=E.size();
            }
        }
        map<pair<int,int>,vector<int>> by;
        for(int i=0;i<int(parts.size());i++)by[{parts[i].p,parts[i].c}].push_back(i);
        for(auto&item:by){
            auto& block=item.second;
            for(int e:block)parts[e].type=per.size();
            per.push_back(block);
            kinds.emplace_back(item.first.first,item.first.second,double(block.size()));
        }
        for(int i=1;i<=n;i++)if(component[i]<0||!mask[i])throw logic_error("incomplete grouping");
    }
    int type(int item)const{return parts[component[item]].type;}
    // For each component v in 1..(2^p-1) labels one linear form.
    struct Basis{
        ids positions{},pivots{};
        int count=0;
        bool insert(int v,int i){
            while(v){
                int j=__builtin_ctz(unsigned(v));
                if(!pivots[j]){pivots[j]=v;positions[count++]=i;return true;}
                v^=pivots[j];
            }
            return false;
        }
    };
    struct Slot{
        int p=0;
        vector<int> rows,cols;
        vector<ids> from,to;
        void clear(){
            rows.clear();cols.clear();from.clear();to.clear();
        }
    };
    // Row order for eliminating a small square minor. The same row swaps
    // are used on the complete generator by the caller.
    template<int D> static bool elimination(const Bits*a,ids& rows,const ids&cols,int p){
        int m[MaxP];
        for(int i=0;i<p;i++){
            int u=0;
            for(int j=0;j<p;j++)u|=int(a[rows[i]].at(cols[j]))<<j;
            m[i]=u;
        }
        for(int j=0;j<p;j++){
            int i=j;while(i<p&&!(m[i]&(1<<j)))i++;
            if(i==p)return false;
            swap(m[i],m[j]);swap(rows[i],rows[j]);
            for(int t=j+1;t<p;t++)if(m[t]&(1<<j))m[t]^=m[j];
        }
        return true;
    }
};
