// Orbit representatives for codes with a cyclic information block in each part.
// No targets, group actions, generators or examples of words are supplied.
#include "wide.hpp"
#include "packing.hpp"
#include <map>
#include <set>
#include <memory>
#include <functional>
#if defined(__AVX512VPOPCNTDQ__) && !defined(SCALAR)
#include <immintrin.h>
#endif
using namespace ac;
namespace blockwave {
inline U mask(int m){return ~U(0)>>(64-m);}
inline U rotate(U x,int m,int s){return s?((x<<s)|(x>>(m-s)))&mask(m):x;}
struct Interrupted{};
template<int D>struct Tail{
    U w[D]{};
    inline Tail plus(const Tail&x)const{
        Tail a;
        for(int p=0;p<D;p++)a.w[p]=w[p]^x.w[p];
        return a;
    }
    inline int weight()const{
        int q=0;for(int p=0;p<D;p++)q+=pop(w[p]);return q;
    }
};
template<int D>struct Block{
    static constexpr int maxq=1+64*63*62/6;
    using Value=Tail<D>;
    int n,m,index,stride;
    int pos[64]{};
    Value row[64];
    int a[64]{},end[65]{};
    static constexpr int padded=(maxq+7)/8*8;
    alignas(64) U v[D][padded]{},where[padded]{};
    Block(const vector<Vec>&g,int k,int block,int s):n(int(g.size())),m(k),index(block),stride(s){
        if(m<1||m>64||n!=(D+1)*k||stride<1||gcd(stride,m)!=1)throw runtime_error("shape or stride");
        Basis B;
        for(int i=0;i<k;i++){pos[i]=stride*i%m;if(!B.insert(g[index*m+pos[i]]))throw runtime_error("non-injective block");}
        for(int i=0;i<n;i++)if(i/m!=index){
            Vec r=0;
            if(!B.express(g[i],r))throw logic_error("block expression");
            while(r){
                int j=bitof(r);r&=r-1;
                row[j].w[i/m-int(i/m>index)]|=U(1)<<(i%m);
            }
        }
        // Verify simultaneous cyclic invariance and common block parity.
        for(int d=0;d<D;d++){
            if(!(pop(row[0].w[d])&1))throw runtime_error("unequal block parities");
            for(int j=0;j<m;j++)if(rotate(row[0].w[d],m,pos[j])!=row[j].w[d])
                throw runtime_error("non-circulant lift");
        }
    }
    int build(int t,int rule,int last){
        for(int i=0;i<t;i++)a[i]=(rule==2?((i+1)*m-1)/t:(rule==1&&i==t-1?m-1:i));
        int ptr=0,q=min(last,t);
        auto put=[&](Value x,U support){
            if(ptr>=maxq)throw logic_error("pair buffer");
            for(int d=0;d<D;d++)v[d][ptr]=x.w[d];
            where[ptr++]=support;
        };
        end[0]=0;
        for(int i=0;i<m;i++){
            if(i>=a[q-1]){
                if(q==1)put(row[i],U(1)<<pos[i]);
                else for(int j=a[q-2];j<i;j++){
                    Value y=row[i].plus(row[j]);U bit=(U(1)<<pos[i])|(U(1)<<pos[j]);
                    if(q==2)put(y,bit);
                    else for(int h=a[0];h<j;h++)put(y.plus(row[h]),bit|(U(1)<<pos[h]));
                }
            }
            end[i+1]=ptr;
        }
        return q;
    }
};
struct Scan:Code{
    using Code::Code;
    int how=2,rankbonus=1,last=3,counting=1,stride=1,reverse=0;
    int t=0,b=0,bidx=0,l=0,threshold=0;
    U total=0,st=0,loops=0,passes=0,until=0;
    map<U,pair<int,int>> orbits;
    vector<Vec> generator(){
        if(k>64||k<1||n%k)throw runtime_error("requires equal contiguous information blocks of length k<=64");
        vector<Vec> g(n);
        for(int i=0;i<k;i++){
            g[f[i]]=unit(i);
            for(int j=0;j<r;j++)if(a[i].at(j))g[p[j]]|=unit(i);
        }
        return g;
    }
    inline void wait_check(){
        if(total>=until){
            until=total+262144;
            if(timeup())throw Interrupted{};
        }
    }
    inline int bound()const{return threshold;}
    template<int D>void record(U inside,const Tail<D>&y){
        int w=t+y.weight();
        if(w>bound())return;
        if(pop(inside)!=t)throw logic_error("support weight");
        U x[D+1]{};
        x[bidx]=inside;
        for(int j=0;j<l;j++)if(j!=bidx){
            x[j]=y.w[j-int(j>bidx)];
            int rj=reverse?l-1-j:j;
            if(pop(x[j])<t+int(rj<b))return;
        }
        Bits full;
        for(int j=0;j<l;j++)for(U bits=x[j];bits;bits&=bits-1)full.flip(j*k+__builtin_ctzll(bits));
        verify(full,w);
        if(w<best){
            best=w;
            cout<<"W "<<elapsed()<<" "<<best;
            for(int j=0;j<n;j++)if(full.at(j))cout<<" "<<j+1;
            cout<<"\n";
        }
        passes++;
        if(!counting)return;
        U key=x[0];int period=k;
        for(int d=1;d<k;d++){
            U v=rotate(x[0],k,d);key=min(key,v);
            if(v==x[0]){period=d;break;}
        }
        auto&dest=orbits[key];
        if(dest.first&&dest.first!=period)throw logic_error("stabilizer");
        dest.first=period;dest.second++;
    }
    template<int D>inline void visit(Block<D>&B,int cnt,U chosen,Tail<D> x){
        if(!cnt)return;
        if(total+U(cnt)<total)throw runtime_error("work counter overflow");
        total+=cnt;loops++;wait_check();
        int maxparity=bound()-t;
        if(maxparity<0)return;
        auto inspect=[&](int j){
            Tail<D> y;
            for(int d=0;d<D;d++)y.w[d]=x.w[d]^B.v[d][j];
            record(chosen|B.where[j],y);
            maxparity=bound()-t;
        };
        int j=0;
#if defined(__AVX512VPOPCNTDQ__) && !defined(SCALAR)
        for(;j+8<=cnt;j+=8){
            __m512i wt=_mm512_setzero_si512();
            for(int d=0;d<D;d++){
                auto z=_mm512_xor_si512(_mm512_set1_epi64(x.w[d]),_mm512_load_si512(B.v[d]+j));
                wt=_mm512_add_epi64(wt,_mm512_popcnt_epi64(z));
            }
            unsigned hits=_mm512_cmp_epu64_mask(wt,_mm512_set1_epi64(maxparity),_MM_CMPINT_LE);
            while(hits){
                int h=j+__builtin_ctz(hits);hits&=hits-1;
                inspect(h);
            }
        }
#endif
        for(;j<cnt;j++){
            int y=0;
            for(int d=0;d<D;d++)y+=pop(x.w[d]^B.v[d][j]);
            if(__builtin_expect(y<=maxparity,0))inspect(j);
        }
    }
    template<int D>void walk(Block<D>&B,int q,int hi,int h,U chosen,Tail<D>x){
        if(h==q){visit(B,B.end[hi],chosen,x);return;}
        for(int i=B.a[h-1];i<hi;i++)
            walk(B,q,i,h-1,chosen|(U(1)<<B.pos[i]),x.plus(B.row[i]));
    }
    template<int D>void go(vector<Vec>g){
        vector<unique_ptr<Block<D>>> blocks;
        l=D+1;
        for(int i=0;i<l;i++)blocks.push_back(make_unique<Block<D>>(g,k,i,stride));
        try{
            for(t=1;t<=k&&l*t<=bound();t++){
                for(b=0;b<l;b++){
                    int lower=l*t+(rankbonus?2*b:0);
                    if(lower>bound())break;
                    bidx=reverse?l-1-b:b;
                    auto&B=*blocks[bidx];st=total;
                    int q=B.build(t,how,last);
                    walk(B,q,k,t,0,Tail<D>{});
                    cout<<"J "<<t<<" "<<bidx<<" "<<lower<<" "<<total-st<<" "<<best<<" "<<elapsed()<<"\n";
                    if(timeup())throw Interrupted{};
                }
            }
        }catch(Interrupted&){
            cout<<"R timeout "<<n<<" "<<k<<" "<<min(best,l*t+min(l,(rankbonus?2*b:0)))<<" "<<min(best,n+1)<<" "<<total<<" "<<loops<<" "<<elapsed()<<"\n";
            return;
        }
        if(best>n)throw logic_error("no word");
        long long cnt=0;
        for(auto&y:orbits){
            cnt+=y.second.first;
            cout<<"C "<<y.first<<" "<<y.second.first<<" "<<y.second.second<<"\n";
        }
        if(bool(counting)!=(cnt>0))throw logic_error("bad count");
        cout<<"R exact "<<n<<" "<<k<<" "<<best<<" "<<best<<" "<<total<<" "<<loops<<" "<<elapsed()<<" "<<cnt<<" "<<orbits.size()<<" "<<passes<<"\n";
    }
    void solve(){
        if(how<0||how>2||rankbonus<0||rankbonus>1||last<1||last>3||counting<0||counting>1||reverse<0||reverse>1)throw runtime_error("settings");
        auto g=generator();
        switch(n/k){
            case 2:go<1>(g);break;
            case 3:go<2>(g);break;
            case 4:go<3>(g);break;
            case 5:go<4>(g);break;
            case 6:go<5>(g);break;
            default:throw runtime_error("supports two to six information blocks");
        }
    }
};
}
#ifndef BLOCKWAVE_LIBRARY
int main(int argc,char**argv){
    try{
        if(argc!=11)throw runtime_error("spectrum H rule bonus last count stride reverse threshold seconds origin");
        cout<<setprecision(12);
        double start=stod(argv[10]);if(!start)start=now();
        auto a=make_unique<blockwave::Scan>(argv[1],stoull(argv[8]),start,stod(argv[9]));
        a->how=stoi(argv[2]);a->rankbonus=stoi(argv[3]);a->last=stoi(argv[4]);a->counting=stoi(argv[5]);a->stride=stoi(argv[6]);a->reverse=stoi(argv[7]);
        a->threshold=stoi(argv[8]);if(a->threshold<1||a->threshold>a->n||a->counting!=1)throw runtime_error("threshold");a->solve();
    }catch(const exception&e){cerr<<e.what()<<endl;return 2;}
}
#endif
