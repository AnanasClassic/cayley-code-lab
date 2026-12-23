#pragma once
#include "localbasis.hpp"
// A part T of the coordinates is underrepresented by the main walk.
// Work in the projection to U=complement(T) and retain lifts to the full code.
// All shortening claims refer to the ambient H, including redundant rows.
namespace opposite {
inline Bits repeated(const Code& c){
    auto g=local_columns(c);
    vector<int> p(c.n);iota(p.begin(),p.end(),0);
    auto less=[&](int i,int j){return lexicographical_compare(g[i].w,g[i].w+16,g[j].w,g[j].w+16);};
    sort(p.begin(),p.end(),less);
    Bits t;
    for(int i=1;i<c.n;i++){
        int a=p[i-1],b=p[i];
        if(g[a].wt()>0&&!less(a,b)){
            if(!t.at(a))t.flip(a);
            if(!t.at(b))t.flip(b);
        }
    }
    return t;
}
inline Bits closure(const Code&c,const vector<int>& pins){
    auto g=local_columns(c);RowSpan space(c.k);
    for(int i:pins)space.insert(g[i]);
    Bits v;for(int j=0;j<c.n;j++)if(!space.insert(g[j],false))v.flip(j);
    return v;
}
inline Bits replica(int n,int m,U seed){
    vector<int> v(n);iota(v.begin(),v.end(),0);mt19937_64 rnd(seed);
    shuffle(v.begin(),v.end(),rnd);
    Bits a;for(int j=0;j<m;j++)a.flip(v[j]);
    return a;
}
struct Projection {
    Code& c;
    int n,m=0,s=0,rank=0;
    Bits set;
    vector<int> inner,outer,pivots,freecols;
    vector<Bits> restriction,column,lift,kernel;
    U tag[N]{};
    explicit Projection(Code& code,Bits chosen):c(code),n(c.n),set(chosen),restriction(c.h),column(n),lift(n){
        for(int i=0;i<n;i++)(set.at(i)?inner:outer).push_back(i);
        m=int(inner.size());
        for(int j:inner){
            int i=s;while(i<int(restriction.size())&&!restriction[i].at(j))i++;
            if(i==int(restriction.size())){freecols.push_back(j);continue;}
            pivots.push_back(j);
            swap(restriction[s],restriction[i]);Bits a=restriction[s];
            for(int t=0;t<int(restriction.size());t++)
                if(t!=s&&restriction[t].at(j))restriction[t].add(a);
            s++;
        }
        vector<Bits> lower(restriction.begin()+s,restriction.end());
        int v=Reveal::eliminate(lower,n,nullptr);
        if(v+s!=c.r)throw logic_error("puncture rank");
        rank=int(outer.size())-v;
        auto lifted=[&](int j){
            Bits b;b.flip(j);
            for(int i=0;i<s;i++)if(restriction[i].at(j))b.flip(pivots[i]);
            return b;
        };
        for(int j:freecols)kernel.push_back(lifted(j));
        if(rank+int(kernel.size())!=c.k)throw logic_error("kernel dimension");
        // A 64-bit linear fingerprint is only a sorting aid. Compare the
        // entire column sum for every equality before using its lift.
        mt19937_64 gen(497102473);
        U u[N];for(int i=0;i<v;i++)u[i]=gen();
        for(int j:outer){
            for(int i=0;i<v;i++)if(lower[i].at(j)){
                column[j].flip(i);tag[j]^=u[i];
            }
            lift[j]=lifted(j);
        }
    }
};
struct Scan{
    Projection &pr;
    Code& c;
    int best=N+1,min_out=N+1;
    Bits bestword;
    long long budget=1000000,examined=0,comparisons=0;
    long long counts[5]{},candidates=0,full=0,passes=0,swaps=0;
    bool complete=true,debug=false,logging=false,halt=false;
    double end=0;
    explicit Scan(Projection&a):pr(a),c(pr.c),end(c.limit){}
    bool stopped(){
        if(halt||c.elapsed()>=end){halt=true;return true;}
        return false;
    }
    inline void record(const Bits&x,int weight,int outside){
        if(!weight)return;
        if(debug){
            c.verify(x,weight);
            int b=0;for(int j:pr.outer)b+=x.at(j);
            if(b!=outside)throw logic_error("incorrect punctured weight");
        }
        if(weight>=best)return;
        best=weight;min_out=outside;bestword=x;
        c.verify(x,best);
        if(logging&&best<c.best){
            double t=c.elapsed();if(t>=c.limit)return;
            c.best=best;
            cout<<"W "<<t<<" "<<best;
            for(int j=0;j<c.n;j++)if(x.at(j))cout<<" "<<j+1;
            cout<<"\nF lift "<<t<<" "<<best<<" "<<min_out<<" "<<passes<<" "<<examined<<" "<<comparisons<<" "<<full<<"\n";
        }
    }
    void visit(int d,Bits lift){
        int b=pr.kernel.size();
        if(b>24||examined+(1LL<<b)-(d==0)>budget){halt=true;return;}
        for(int i=0;i<(1<<b);i++){
            if(i)lift.add(pr.kernel[__builtin_ctz(i)]);
            if(i==0&&d==0)continue;
            if(!(examined&2047)&&stopped())return;
            ++examined;counts[d]++;record(lift,lift.wt(),d);
        }
    }
    void exact(int radius){
        if(radius<0||radius>4)throw logic_error("projection radius");
        visit(0,Bits{});
        struct Pair{U key;int a,b;};
        vector<Pair> table;
        if(radius>=3)table.reserve(bin(pr.outer.size()));
        for(int i:pr.outer){
            if(!radius||stopped())break;
            if(!pr.column[i].wt())visit(1,pr.lift[i]);
            if(radius==1)continue;
            for(int j:pr.outer){
                if(j>=i||halt)break;
                U h=pr.tag[j]^pr.tag[i];
                if(!h){
                    Bits z=pr.column[i];z.add(pr.column[j]);
                    if(!z.wt()){
                        Bits x=pr.lift[i];x.add(pr.lift[j]);visit(2,x);
                    }
                }
                if(radius>=3)table.push_back({h,j,i});
            }
        }
        auto less=[](Pair x,Pair y){return x.key<y.key;};
        if(!halt&&radius>=3){
            sort(table.begin(),table.end(),less);
            for(int i:pr.outer){
                if(stopped())break;
                auto it=lower_bound(table.begin(),table.end(),Pair{pr.tag[i],0,0},less);
                for(;it!=table.end()&&it->key==pr.tag[i]&&!halt;it++){
                    if(i>=it->a)continue;
                    Bits a=pr.column[i];a.add(pr.column[it->a]);a.add(pr.column[it->b]);
                    if(!a.wt()){Bits x=pr.lift[i];x.add(pr.lift[it->a]);x.add(pr.lift[it->b]);visit(3,x);}
                }
            }
            if(radius>=4&&!halt)for(size_t u=0,v=0;u<table.size()&&!halt;u=v){
                if(stopped())break;
                v=u+1;while(v<table.size()&&table[v].key==table[u].key)++v;
                for(size_t i=u;i<v&&!halt;i++)for(size_t j=u;j<v&&!halt;j++){
                    auto a=table[i],b=table[j];
                    if(a.b>=b.a)continue;
                    Bits t=pr.column[a.a];t.add(pr.column[a.b]);t.add(pr.column[b.a]);t.add(pr.column[b.b]);
                    if(!t.wt()){
                        Bits x=pr.lift[a.a];x.add(pr.lift[a.b]);x.add(pr.lift[b.a]);x.add(pr.lift[b.b]);visit(4,x);
                    }
                }
            }
        }
        if(halt)complete=false;
    }
};

#include "pjoin.inc"
struct Walk:Scan{
    int style=0,tilt=0;
    Bits zone;
    PairBins bins;
    using Scan::Scan;
    template<int D>void run(int rounds,int changes,int width,U seed){
        if(!rounds||pr.rank<1||stopped())return;
        mt19937_64 rnd(seed);
        vector<int> columns=pr.outer;
        shuffle(columns.begin(),columns.end(),rnd);
        const int M=pr.rank,t=int(columns.size())-M,n=c.n;
        if(style&4)stable_partition(columns.begin(),columns.end(),[&](int i){return !zone.at(i);});
        vector<Bits> z(c.k+2);
        for(int i=0;i<c.k;i++){
            z[i].flip(c.f[i]);
            for(int j=0;j<c.r;j++)if(c.a[i].at(j))z[i].flip(c.p[j]);
        }
        vector<int> f,r;
        for(int j:columns){
            int k=f.size();int u=k;
            while(u<c.k&&!z[u].at(j))++u;
            if(u==c.k){r.push_back(j);continue;}
            f.push_back(j);
            swap(z[k],z[u]);Bits b=z[k];
            for(int l=0;l<c.k;l++)if(l!=k&&z[l].at(j))z[l].add(b);
        }
        if(int(r.size())!=t||int(f.size())!=M)throw logic_error("projected basis");
        vector<Bits> residue(M+2);
        for(int i=0;i<M;i++)for(int j=0;j<t;j++)if(z[i].at(r[j]))residue[i].flip(j);
        // Keep full lifts as codewords. Only the length-t auxiliary vector
        // changes its coordinate interpretation during a basis exchange.
        const int copies=int(pr.kernel.size())<=3?1<<int(pr.kernel.size()):1;
        auto inspect=[&](Bits&b,int outside){
            int w=0;candidates++;
            for(int i=0;i<copies;i++){
                if(i)b.add(pr.kernel[__builtin_ctz(i)]);
                full++;w=0;
                for(int l=0;l<D;l++)w+=pop(b.w[l]);
                if(w<best||debug){
                    if(outside<0){
                        outside=0;
                        for(int l=0;l<D;l++)outside+=pop(b.w[l]&~pr.set.w[l]);
                    }
                    record(b,w,outside);
                }
            }
        };
        if(style&1){
            if(copies!=1||M!=c.k)throw logic_error("lifts");
            bins.setup(M,t,style,tilt,width,seed);
        }
        alignas(64) U visible[N];
        for(int e=0;e<rounds&&!stopped();e++){
            if(e)for(int j=0;j<changes&&t;j++){
                for(int it=0;it<32;it++){
                    int i=rnd()%M,u=rnd()%t;
                    if(!residue[i].at(u))continue;
                    if((style&4)&&!zone.at(f[i])&&zone.at(r[u]))continue;
                    Bits a=residue[i];a.flip(u);Bits b=z[i];
                    for(int l=0;l<M;l++)if(l!=i&&residue[l].at(u)){
                        for(int h=0;h<(t+63)/64;h++)residue[l].w[h]^=a.w[h];
                        for(int h=0;h<D;h++)z[l].w[h]^=b.w[h];
                    }
                    swap(f[i],r[u]);++swaps;break;
                }
            }
            int off=int(rnd()%max(1,t-63));
            ++passes;
            for(int i=0;i<M;i++){
                if(debug){
                    c.verify(z[i],z[i].wt());
                    for(int j=0;j<t;j++)if(residue[i].at(j)!=z[i].at(r[j]))throw logic_error("residue disagreement");
                    for(int l=0;l<M;l++)if(z[i].at(f[l])!=(i==l))throw logic_error("wrong projection");
                }
                if((style&1)&&!(style&8))continue;
                U v=residue[i].slice(off);
                visible[i]=v;
                if(pop(v)<width){
                    Bits b=z[i];inspect(b,1+residue[i].wt());
                }
                for(int j=0;j<i;j++){
                    if(__builtin_expect(pop(v^visible[j])<=width-2,0)){
                        Bits b=z[i];b.add(z[j]);Bits a=residue[i];a.add(residue[j]);inspect(b,2+a.wt());
                    }
                }
            }
            if(!(style&1)||(style&8))comparisons+=M+bin(M);
            if(style&1){
                bins.pass<D>(t,residue,z,inspect,debug);
                comparisons+=8LL*bin(M-M/2+1);
            }
        }
        if(int(f.size())+int(r.size())>n)throw logic_error("impossible length");
    }
    void run(int rounds,int changes,int width,U seed){
        if(c.n<=256)run<4>(rounds,changes,width,seed);
        else if(c.n<=512)run<8>(rounds,changes,width,seed);
        else run<16>(rounds,changes,width,seed);
    }
};
} // namespace opposite
