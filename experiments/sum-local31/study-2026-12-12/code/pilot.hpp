#pragma once
#include "reveal.hpp"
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
// Discover short check rows from three or four systematic rows. The
// order of the four indices is fixed, so each support has one split.
// All returned rows remain in the row space of H.
struct HigherChecks{
    struct Pair{uint16_t l,m;int next;};
    vector<int> index;
    vector<Pair> records;
    mt19937_64 rnd;
    int style=0;
    long long joined=0,probes=0,truncated=0,visited=0;
    int passes=0;
    explicit HigherChecks(int style0,U seed):rnd(seed^734295501ULL),style(style0){}
    template<int D>void scan(Reveal&R,const vector<Bits>&a,int limit,int order[]){
        const int m=R.rank,k=R.n-m;
        if(!style||m<12||k<65||limit<3)return;
        // An inexpensive stop on matrices with many dependent coordinates.
        int small=0,total=0;
        for(int d=1;d<=limit;d++){
            int t=int(R.found[d].rows.size());if(d<=4)small+=t;
            total+=t;
        }
        if(!(style&16)&&(small>=max(2,m/60)||total>3*m))return;
        int tier=style&3;
        bool triple=tier!=2,quad=tier>=2;
        if(!tier)return;
        // In the eliminated representation, pivot columns are not marked in
        // the key. Uniform selection uses an independent random stream.
        int i=0,sz=0,available[N];
        for(int j=0;j<R.n;j++){
            int x=order[j];
            if(i<m&&a[i].at(x)){
                // Columns before the next pivot can be nonzero on previous
                // rows only. A 1 here therefore identifies that pivot.
                ++i;
            }else available[sz++]=x;
        }
        if(i!=m||sz!=k)throw logic_error("residual support");
        ++passes;
        const int shift=((style>>2)&3);
        int bits=quad?(shift==0?16:shift==1?13:shift==2?18:11):
              (shift==0?11:shift==1?9:shift==2?14:7);
        int cap=1<<bits;
        index.assign(cap,-1);
        records.clear();
        records.reserve(quad?bin(m)+m:m);
        unsigned key[N];fill_n(key,m,0);
        // Rows are relabelled to vary the ordering of long buckets.
        int row[N];iota(row,row+m,0);shuffle(row,row+m,rnd);
        for(int t=0;t<bits;t++){
            int j=int(uniform_int_distribution<int>(t,k-1)(rnd));
            swap(available[t],available[j]);
            int col=available[t];
            for(int u=0;u<m;u++)key[u]|=unsigned(a[row[u]].at(col))<<t;
        }
        auto put=[&](unsigned addr,int x,int y){
            records.push_back({uint16_t(x),uint16_t(y),index[addr]});
            index[addr]=int(records.size())-1;
        };
        // At j, insert all pairs ending in j-1 and possibly the corresponding
        // singleton. Probe pairs starting at j. The zero row has label m.
        for(int j=1;j<m-1;j++){
            int b=j-1;
            if(quad)for(int e=0;e<b;e++)put(key[e]^key[b],e,b);
            if(triple)put(key[b],m,b);
            for(int l=j+1;l<m;l++){
                int pos=index[key[j]^key[l]],depth=0;
                ++probes;
                while(pos!=-1){
                    if(depth==8){++truncated;break;}
                    ++depth;++visited;
                    auto p=records[pos];
                    pos=p.next;
                    if(!(p.m<j&&(p.l<p.m||p.l==m)))throw logic_error("bad record order");
                    int w=0;
                    const Bits &a2=a[row[p.m]],&a3=a[row[j]],&a4=a[row[l]];
                    if(p.l==m){
                        for(int t=0;t<D;t++)w+=pop(a2.w[t]^a3.w[t]^a4.w[t]);
                    }else{
                        const Bits &a1=a[row[p.l]];
                        for(int t=0;t<D;t++)w+=pop(a1.w[t]^a2.w[t]^a3.w[t]^a4.w[t]);
                    }
                    if(w<=limit&&w>0&&R.found[w].rows.size()<2048){
                        ++joined;Bits v=a2;v.add(a3);v.add(a4);
                        if(p.l<m)v.add(a[row[p.l]]);
                        R.found[w].add(v,R.n);
                    }
                }
            }
        }
    }
};

struct Relations {
    // Collect small parity checks in order of increasing support.
    vector<Bits> row,detected;
    int high=0;
    long long joined=0,probes=0,truncated=0,visited=0;
    int extended=0;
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
        HigherChecks extra(high,seed);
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
            if(high){
                if(n<=256)extra.scan<4>(rec,a,maxDegree,order);
                else if(n<=512)extra.scan<8>(rec,a,maxDegree,order);
                else extra.scan<16>(rec,a,maxDegree,order);
            }
            ++passes;
            if(it==3){
                bool empty=true;
                for(int d=1;d<=maxDegree;d++)if(!rec.found[d].rows.empty())empty=false;
                if(empty)break;
            }
        }
        joined=extra.joined;probes=extra.probes;truncated=extra.truncated;visited=extra.visited;extended=extra.passes;
        RowSpan marked(n);
        for(int d=1;d<=maxDegree;d++){
            auto& g=rec.found[d].rows;
            shuffle(g.begin(),g.end(),rec.rnd);seen+=g.size();
            for(auto&v:g){detected.push_back(v);if(marked.insert(v))row.push_back(v);}
        }
    }
};
