#pragma once
#include "wide.hpp"
#include <numeric>
#include <array>
#include <utility>
namespace coverage {
// An information set is not assumed. Column order and rank of the supplied
// projection never enter the uniform-mask probability calculation.
struct Metrics{
    int rank=0,tail=0,checks=0,size=0;
    long long joined=0,pruned=0,examined=0,hits=0,queries=0;
    bool complete=true;
    long long skip=0,chains=0,over=0;
    bool enabled=false;
};
// Row echelon updates in which the cheapest row wins each pivot. At any
// cutoff the rows through that cost span all received rows through that cost.
struct Filtration {
    struct Item{Bits v,source;int weight=0;long long label=0;};
    int n,count=0,sum=0;
    long long order=0;
    vector<Item> cache;
    explicit Filtration(int length):n(length),cache(length){}
    static int leading(const Bits&x){
        for(int i=0;i<16;i++)if(x.w[i])return 64*i+__builtin_ctzll(x.w[i]);
        return -1;
    }
    inline bool put(const Bits&x,int weight){
        if(!weight)throw logic_error("empty record");
        Item it{x,x,weight,++order};
        bool changed=false;
        for(;;){
            int pos=leading(it.v);
            if(pos<0)return changed;
            if(pos>=n)throw logic_error("support overflow");
            Item &a=cache[pos];
            if(!a.weight){
                count++;sum+=it.weight;a=it;return true;
            }
            // Strict total order is necessary to retain actual independent
            // source vectors even when several costs agree.
            if(it.weight<a.weight||(it.weight==a.weight&&it.label<a.label)){
                sum+=it.weight-a.weight;swap(it,a);changed=true;
            }
            it.v.add(a.v);
        }
    }
    int dim(int limit)const{
        int q=0;for(auto&r:cache)q+=r.weight&&r.weight<=limit;
        return q;
    }
    int integral(int limit)const{
        // Sum of ranks at thresholds 1..limit, if all costs are <=limit.
        return (limit+1)*count-sum;
    }
    vector<Bits> ordered()const{
        vector<pair<int,int>> u;
        for(int i=0;i<n;i++)if(cache[i].weight)u.emplace_back(cache[i].weight,i);
        sort(u.begin(),u.end());
        vector<Bits> ans;for(auto &z:u)ans.push_back(cache[z.second].source);
        return ans;
    }
};
struct Uniform {
    struct Link{U key;int next,x,y;};
    vector<int> last;
    vector<Link> links;
    vector<Bits> rows;
    Bits occupied;
    U key[N+1]{};
    int lift[N+1]{},pivot[N]{},dependent[N]{};
    int n,r;
    Metrics m;
    U mask=0;long long cap=0;
    vector<Bits> residues,full;
    vector<unsigned char> pure;
    const Filtration* prior=nullptr;
    int maxTail=0,policy=0;
    bool extended=false;
    static inline U mixer(U x){
        x+=0x9e3779b97f4a7c15ULL;x=(x^(x>>30))*0xbf58476d1ce4e5b9ULL;
        x=(x^(x>>27))*0x94d049bb133111ebULL;return x^(x>>31);
    }
    inline bool same(int i,int j,int a,int b)const{
        for(int t=0;t<(n+63)/64;t++)
            if(residues[lift[i]].w[t]^residues[lift[j]].w[t]^residues[lift[a]].w[t]^residues[lift[b]].w[t])return false;
        return true;
    }
    inline bool skip(int at,int i,int j){
        if(!m.enabled||policy<2||at<0)return false;
        auto&first=links[at];
        if(!pure[first.key&mask]||!same(i,j,first.x,first.y))return false;
        ++m.chains;return true;
    }
    void labels(){
        // All labels belong to C / R. Their zero test is exact. An arbitrary
        // linear fingerprint is only used to choose a candidate bucket.
        m.enabled=false;
        if(!prior||prior->count==0||!policy)return;
        residues=rows;
        for(int i=r-1;i>=0;i--){
            auto&x=residues[i];
            for(int j=0;j<n;j++)if(x.at(j)&&prior->cache[j].weight)x.add(prior->cache[j].v);
            if(i>=m.rank&&x.wt())return;
        }
        m.enabled=true;
    }
    double deadline=0.;
    explicit Uniform(int length,int dimension):n(length),r(dimension){
        if(n<1||n>N||r<0||r>n)throw logic_error("unsupported rank");
    }
    template<int D,class Report>
    inline void test(int w,int a,int b,int c,int d,int bound,Report&report){
        // The combination of pivot rows is an exact lift for a zero key.
        // Gray shifts through the kernel give all lifts without duplication.
        int v=lift[a],x=lift[b],y=lift[c],z=lift[d];
        if(extended){
            for(int t=0;t<(m.checks+63)/64;t++)if(full[a].w[t]^full[b].w[t]^full[c].w[t]^full[d].w[t]){
                ++m.over;return;
            }
        }
        if(m.enabled&&same(a,b,c,d)){++m.skip;return;}
        Bits q;++m.joined;
        int outside=0;
        for(int i=0;i<D;i++){
            q.w[i]=rows[v].w[i]^rows[x].w[i]^rows[y].w[i]^rows[z].w[i];
            outside+=pop(q.w[i]&~occupied.w[i]);
        }
        if(outside>bound){++m.pruned;return;}
        if(m.tail>maxTail){m.complete=false;return;}
        int total=1<<m.tail;
        for(int i=0;i<total;i++){
            int wt=outside;
            if(m.tail){
                if(i){
                    const auto &u=rows[m.rank+__builtin_ctz(i)];
                    for(int t=0;t<D;t++)q.w[t]^=u.w[t];
                }
                wt=0;for(int t=0;t<D;t++)wt+=pop(q.w[t]);
            }
            if(wt<w)throw logic_error("inconsistent lift");
            ++m.examined;
            if(wt&&wt<=bound){++m.hits;report(q,wt);}
            if(!(m.examined&1023)&&now()>=deadline){m.complete=false;return;}
            if(m.examined>=cap){m.complete=false;return;}
        }
    }
    inline void add(U u,int i,int j){
        unsigned x=unsigned(u&mask);
        if(m.enabled&&policy>=2&&last[x]!=-1&&pure[x]){
            auto &top=links[last[x]];
            if(!same(i,j,top.x,top.y))pure[x]=0;
        }
        links.push_back({u,last[x],i,j});last[x]=int(links.size())-1;
    }
    template<int D,class Report>
    void enumerate(int a,int bound,Report &report){
        int l=m.size;
        if(!m.complete)return;
        test<D>(0,l,l,l,l,bound,report);
        if(!a||!m.complete)return;
        for(int i=0;i<l&&m.complete;i++)if(!key[i])test<D>(1,i,l,l,l,bound,report);
        if(a<2||!m.complete)return;
        // For a query (i,j) we can use all singletons and pairs ending
        // strictly before i. This gives one split for every support.
        int k=a==4?min(18,m.checks):min(12,m.checks);
        last.assign(1<<k,-1);mask=(U(1)<<k)-1;
        links.clear();if(m.enabled&&policy>=2)pure.assign(last.size(),1);
        if(a==2){
            for(int i=0;i<l&&m.complete;i++){
                U u=key[i];++m.queries;
                int first=last[u&mask];
                for(int at=skip(first,i,l)?-1:first;at>=0&&m.complete;at=links[at].next){
                    auto&p=links[at];
                    if(p.key==u)test<D>(2,p.x,i,l,l,bound,report);
                }
                add(u,i,l);
            }
            return;
        }
        if(a==4)links.reserve(size_t(l)*(l+1)/2);
        for(int i=0;i<l-1&&m.complete;i++){
            if(a>=3&&i){
                add(key[i-1],i-1,l);
                if(a==4)for(int j=0;j<i-1;j++)add(key[j]^key[i-1],j,i-1);
            }
            for(int j=i+1;j<l&&m.complete;j++){
                if(!(++m.queries&16383)&&now()>=deadline){m.complete=false;return;}
                U u=key[i]^key[j];
                if(!u)test<D>(2,i,j,l,l,bound,report);
                if(a<3||skip(last[u&mask],i,j))continue;
                for(int at=last[u&mask];at>=0&&m.complete;at=links[at].next){
                    auto &p=links[at];
                    if(p.key==u)test<D>(p.y==l?3:4,p.x,p.y,i,j,bound,report);
                    if(!((m.joined+m.over+m.skip)&8191)&&now()>=deadline){m.complete=false;return;}
                }
            }
        }
    }
    template<class Report>
    Metrics scan(const vector<Bits>&basis,const vector<int>&positions,int a,int bound,
                 Report&& report,double end=1.e90,long long visits=10000000,int tails=18){
        if(int(basis.size())!=r||a<0||a>4||bound<0||bound>n||visits<=0||tails<0||tails>24)throw logic_error("projection argument");
        rows=basis;m=Metrics{};m.size=positions.size();
        if(m.size<0||m.size>n)throw logic_error("projection size");
        Bits marked;cap=visits;deadline=end;
        int j=0;
        for(int i:positions){
            if(i<0||i>=n||marked.at(i))throw logic_error("projection position");
            marked.flip(i);
            int k=m.rank;
            while(k<r&&!rows[k].at(i))++k;
            if(k==r){dependent[m.checks++]=i;lift[j++]=r;continue;}
            swap(rows[k],rows[m.rank]);k=m.rank;
            const auto v=rows[k];
            for(int i0=0;i0<r;i0++)if(i0!=k&&rows[i0].at(i))rows[i0].add(v);
            lift[j++]=k;pivot[m.rank++]=i;
        }
        m.tail=r-m.rank;
        maxTail=tails;extended=m.checks>63;
        if(now()>=deadline){
            m.complete=false;return m;
        }
        occupied=Bits{};
        for(int i=m.rank;i<r;i++)for(int u=0;u<(n+63)/64;u++){
            if(marked.w[u]&rows[i].w[u])throw logic_error("kernel error");
            occupied.w[u]|=rows[i].w[u];
        }
        rows.emplace_back(); // zero lift for dependent or padding label
        lift[j]=r;key[j]=0;
        labels();
        if(m.tail>tails&&!m.enabled){m.complete=false;return m;}
        if(extended)full.assign(m.size+1,Bits{});
        int count=0;
        for(int i=0;i<m.size;i++){
            int x=lift[i];
            if(extended){
                if(x==r){
                    key[i]=mixer(count);full[i].flip(count++);
                }else{
                    key[i]=0;
                    for(int k=0;k<m.checks;k++)if(rows[x].at(dependent[k])){
                        key[i]^=mixer(k);full[i].flip(k);
                    }
                }
                continue;
            }
            if(x==r){key[i]=U(1)<<count++;continue;}
            U pat=0;
            for(int k=0;k<m.checks;k++)pat|=U(rows[x].at(dependent[k]))<<k;
            key[i]=pat;
        }
        if(count!=m.checks)throw logic_error("rank bookkeeping");
        if(n<=128)enumerate<2>(a,bound,report);
        else if(n<=256)enumerate<4>(a,bound,report);
        else if(n<=512)enumerate<8>(a,bound,report);
        else enumerate<16>(a,bound,report);
        return m;
    }
};
}
