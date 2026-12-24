#pragma once
#include "reveal.hpp"
// Small relations in the parity space give local subcodes of the generator.
// The generator itself determines which coordinates are fixed by a set of labels.
struct RowSpan {
    vector<Bits> v;
    explicit RowSpan(int n):v(n){}
    static inline int lead(const Bits& b){
        for(int j=0;j<16;j++)if(b.w[j])return 64*j+__builtin_ctzll(b.w[j]);
        return -1;
    }
    inline bool insert(Bits b,bool put=true){
        for(;;){
            int pos=lead(b);if(pos<0)return false;
            if(!v[pos].at(pos)){if(put)v[pos]=b;return true;}
            b.add(v[pos]);
        }
    }
};
struct Relations {
    // Collect small parity checks in order of increasing support.
    vector<Bits> row;
    int passes=0,seen=0;
    template<int D> static void scan(Reveal&R,const vector<Bits>&a,int maxDegree){
        int w[N]{};
        for(int i=0;i<R.rank;i++){
            w[i]=a[i].wt();
            if(w[i]>0&&w[i]<=maxDegree)R.found[w[i]].add(a[i],R.n);
            for(int j=0;j<i;j++){
                if(abs(w[i]-w[j])>maxDegree)continue;
                int t=0;for(int u=0;u<D;u++)t+=pop(a[i].w[u]^a[j].w[u]);
                // A disjoint union cannot beat its two smaller constituents.
                if(t<=0||t>maxDegree||t>=w[i]+w[j])continue;
                Bits z=a[i];z.add(a[j]);R.found[t].add(z,R.n);
            }
        }
    }
    void discover(const vector<Bits>&h,int n,int r,int maxDegree,int count,U seed){
        if(!maxDegree)return;
        Reveal rec(h,n,seed);
        if(n<1||n>N||r>N||maxDegree<1||maxDegree>16)throw logic_error("parameters");
        rec.rank=r;
        for(auto&v:h){
            int d=v.wt();
            if(d>0&&d<=maxDegree)rec.found[d].add(v,n);
        }
        int order[N];iota(order,order+n,0);
        // Keep the search stream independent of the production basis walk.
        vector<Bits> a=h;
        for(int it=0;it<count;it++){
            shuffle(order,order+n,rec.rnd);
            if(it&&n>=256&&it%4==3){
                int score[N]{};
                for(int d=1;d<=maxDegree;d++)
                    for(int i=0;i<n;i++)score[i]+=rec.found[d].col[i]*(maxDegree+1-d);
                stable_sort(order,order+n,[&](int i,int j){return score[i]>score[j];});
            }
            if(Reveal::eliminate(a,n,order)!=r)throw logic_error("check space rank");
            if(n<=256)scan<4>(rec,a,maxDegree);
            else if(n<=512)scan<8>(rec,a,maxDegree);
            else scan<16>(rec,a,maxDegree);
            ++passes;
            if(it==3){
                bool empty=true;
                for(int d=1;d<=maxDegree;d++)if(!rec.found[d].rows.empty())empty=false;
                if(empty)break;
            }
        }
        RowSpan marked(n);
        for(int d=1;d<=maxDegree;d++){
            auto& g=rec.found[d].rows;
            shuffle(g.begin(),g.end(),rec.rnd);seen+=g.size();
            for(auto&v:g)if(marked.insert(v))row.push_back(v);
        }
    }
};
// Generator columns in current information coordinates.
inline vector<Bits> local_columns(const Code& c){
    vector<Bits> g(c.n);
    for(int i=0;i<c.k;i++){
        g[c.f[i]].flip(i);
        for(int j=0;j<c.r;j++)if(c.a[i].at(j))g[c.p[j]].flip(i);
    }
    return g;
}
struct Frozen {
    int closure=0,local=0,rank=0;
    vector<int> columns;
    void choose(const Code& c,const Relations& q,int cap,int kind,U seed,bool validate){
        auto g=local_columns(c);
        mt19937_64 rnd(seed);
        vector<int> order(c.n);iota(order.begin(),order.end(),0);
        vector<int> priority;vector<bool> known(c.n);
        for(auto &r:q.row){
            shuffle(order.begin(),order.end(),rnd);Bits yy;
            for(int j:order)if(r.at(j)){
                if(validate)yy.add(g[j]);
                if(!known[j]){priority.push_back(j);known[j]=true;}
            }
            if(validate&&yy.wt())throw logic_error("bad local relation");
        }
        local=int(priority.size());
        RowSpan independent(c.k);
        for(int x:priority)if(independent.insert(g[x]))rank++;
        int target=min({rank,cap,c.k-12});
        if(kind==3){priority=order;shuffle(priority.begin(),priority.end(),rnd);}
        if(kind==4)shuffle(priority.begin(),priority.end(),rnd);
        RowSpan marked(c.k);
        for(int j:priority){
            if(int(columns.size())>=target)break;
            if(marked.insert(g[j]))columns.push_back(j);
        }
        if(int(columns.size())!=target)throw logic_error("cannot fix independent coordinates");
        for(auto&v:g)closure+=!marked.insert(v,false);
    }
};
