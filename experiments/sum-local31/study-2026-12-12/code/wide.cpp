// Finite-length binary minimum-weight search. Single-threaded C++17.
// An experimental sweep over two lists in a systematic basis.
// Hit only after the actual codeword has been reconstructed and checked.
#include "wide.hpp"
#include <sstream>
#include <memory>
#include <limits>
#if defined(__AVX512VPOPCNTDQ__)
#include <immintrin.h>
#endif

struct Solver : Code {
    using Code::Code;
    static constexpr int TableSize=65536;
    alignas(64) U table[TableSize], sig[N+32];
    int rowid[N+32];
    int split=50, steps=4, width=0, tau=15, period=0;
    bool ext=false, check=getenv("VALIDATE")!=nullptr;
    long long budget_bases=numeric_limits<long long>::max();
    long long count3=0;
    int L,R,B,C,mask,soft;
    void choose(int group){
        // The extra unit vectors have no free coordinate.
        if(!width)width=clamp(int(round(log2(max(1,bin(k/2))))),6,16);
        width=min(width,r);
        if(width<0||width>16||tau<0||tau>48||steps<0||steps>512||split<5||split>95||period<0)throw runtime_error("invalid arguments");
        B=1<<width;
        soft=min(width,group); C=width-soft;
        mask=B-1;
        int left=clamp(k*split/100,0,min(256-(ext?C:0),k));
        L=left+(ext?C:0);
        R=k+(ext?C:0);
        for(int j=0;j<left;j++)rowid[j]=j;
        for(int j=left;j<L;j++)rowid[j]=-1;
        for(int j=L;j<R;j++)rowid[j]=j-L+left;
        if(k<32 && !period)period=1;
    }
    template<int D> inline void exchange(){
        if(!r)return;
        for(int it=0;it<32;it++){
            int i=moves()%k,j=moves()%r;if(!a[i].at(j))continue;
            Bits t=a[i];t.flip(j);
            // The new pivot at j represents the old free coordinate i.
            const U bit=U(1)<<(j&63);
            for(int b=0;b<k;b++){
                U q=U(0)-U((a[b].w[j>>6]&bit)!=0);
                for(int l=0;l<D;l++)a[b].w[l]^=t.w[l]&q;
            }
            a[i]=t;a[i].flip(j);swap(f[i],p[j]);swaps++;break;
        }
    }
    inline void advance(){
        if(bases && bases%2048==0)restart();
        else if(r<=128){for(int i=0;i<steps;i++)exchange<2>();}
        else if(r<=256){for(int i=0;i<steps;i++)exchange<4>();}
        else if(r<=512){for(int i=0;i<steps;i++)exchange<8>();} else for(int i=0;i<steps;i++)exchange<16>();
        bases++;
    }
    inline void collide(U record,int b,int c){
        int id=record&65535;if(!id)return;
        int i=rowid[id>>8],j=rowid[id&255];
        int indices[4]={rowid[b],rowid[c],i,j};
        if(j>=0 && i>=0)score<4>(indices);
        else if(i>=0||j>=0){indices[2]=max(i,j);score<3>(indices);}
        else score<2>(indices);
    }
    inline void streaming_collision(U record,int b,int c){
        int id=record&65535;if(!id)return;
        int i=id>>8,j=id&255;
        if(i==b || j==b || i==c || j==c)return;
        quad(i,j,b,c);
    }
    template<int LG> inline void visit(U s,int b,int c){
        // Low LG address bits are reintroduced in the 48-bit score.
        constexpr int G=1<<LG;
        U* row=table+((s&mask)&~U(G-1));
        U rhs=s&~U(65535);
#if defined(__AVX512VPOPCNTDQ__) && !defined(SCALAR)
        if constexpr(G==8){
            __m512i diff=_mm512_xor_si512(_mm512_set1_epi64(rhs),_mm512_load_si512(row));
            __m512i pc=_mm512_popcnt_epi64(_mm512_srli_epi64(diff,16));
            unsigned m=_mm512_cmp_epu64_mask(pc,_mm512_set1_epi64(tau),_MM_CMPINT_LE);
            while(m){int id=__builtin_ctz(m);m&=m-1;collide(row[id],b,c);}
            return;
        }
#ifdef __AVX512VL__
        if constexpr(G==4){
            __m256i diff=_mm256_xor_si256(_mm256_set1_epi64x(rhs),_mm256_load_si256((const __m256i*)row));
            __m256i pc=_mm256_popcnt_epi64(_mm256_srli_epi64(diff,16));
            unsigned m=_mm256_cmp_epu64_mask(pc,_mm256_set1_epi64x(tau),_MM_CMPINT_LE);
            while(m){int id=__builtin_ctz(m);m&=m-1;collide(row[id],b,c);}
            return;
        }
#endif
#endif
        if constexpr(G==1){
            U rec=row[0];
            if(__builtin_expect(pop((rec^s)>>16)<=tau,0))collide(rec,b,c);
        }else{
            for(int l=0;l<G;l++){
                U rec=row[l];
                if(__builtin_expect(pop((rec^s)>>16)<=tau,0))collide(rec,b,c);
            }
        }
        (void)rhs;
    }
    template<int LG> void sweep(){
        constexpr int G=1<<LG;
        int offset=windows()%max(1,r-63);
        // key low bits are the soft tags, remaining address bits are hard.
        // Observe disjoint coordinates for hard and soft tests in a fixed basis.
        for(int j=0;j<R;j++){
            int i=rowid[j];
            U u=(i<0)?(U(1)<<(j-L+C+LG)):a[i].slice(offset);
            U z=u&~U(65535);
            if constexpr(LG>0)z=(z&~(U(G-1)<<16))|((u&(G-1))<<16);
            sig[j]=z|(u&mask);
        }
        memset(table,0,B*sizeof(U));
        for(int i=1;i<L;i++){
            U x=sig[i];
            for(int j=0;j<i;j++){
                U s=x^sig[j];
                table[s&mask]=(s&~U(65535))|U((i<<8)|j);
            }
        }
        for(int b=L+1;b<R;b++){
            U x=sig[b];
            for(int c=L;c<b;c++)visit<LG>(x^sig[c],b,c);
        }
        inserts+=bin(L);queries+=bin(R-L);quick+=1LL*G*bin(R-L);
    }
    void stream(){
        int offset=windows()%max(1,r-63);
        for(int j=0;j<k;j++)sig[j]=a[j].slice(offset);
        memset(table,0,B*sizeof(U));
        for(int i=1;i<k;i++){
            U x=sig[i];
            for(int j=0;j<i;j++){
                U s=x^sig[j];U rec=table[s&mask];
                table[s&mask]=(s&~U(65535))|U((i<<8)|j);
                if(__builtin_expect(pop((rec^s)>>16)<=tau,0))streaming_collision(rec,i,j);
            }
        }
        inserts+=bin(k);queries+=bin(k);quick+=bin(k);
    }
    template<int LG> void run(){
        if constexpr(LG<0){
            if(k>256)throw runtime_error("stream requires k<=256");
        }
        choose(max(0,LG));
        while(!timeup() && bases<budget_bases && best>1){
            advance();
            if(period && bases%period==0)singles_pairs();
            if constexpr(LG<0)stream();
            else if(LG>width)sweep<0>();
            else sweep<LG>();
            if(check)validate_basis();
        }
    }
    void dispatch(string m){
        if(m=="sa")run<0>();
        else if(m=="sb")run<1>();
        else if(m=="sc")run<2>();
        else if(m=="sd")run<3>();
        else if(m=="st")run<-1>();
        else throw runtime_error("unknown method "+m);
    }
    void solve(string options){
        replace(options.begin(),options.end(),'-',' ');
        istringstream opt(options);
        string name;int e=0;
        opt>>name>>width>>tau>>steps>>split>>e>>period;
        ext=e!=0;
        if(k==0)throw runtime_error("kernel is trivial");
        singles_pairs();
        if(check)validate_basis();
        dispatch(name);stats();
    }
};
#ifndef SOLVER_LIBRARY
int main(int argc,char** argv){
    try{
        if(argc<5)throw runtime_error("Usage: sweep H method seed seconds [origin] [rounds]");
        double origin=argc>=6?stod(argv[5]):now();
        U seed=stoull(argv[3]);double limit=stod(argv[4]);
        if(!isfinite(limit)||limit<=0.)throw runtime_error("time must be positive");
        cout<<setprecision(12);
        unique_ptr<Solver> s(new Solver(argv[1],seed,origin,limit));
        if(argc>=7)s->budget_bases=stoll(argv[6]);
        if(getenv("ROUNDS"))s->budget_bases=stoll(getenv("ROUNDS"));
        if(getenv("TIES"))s->tie_limit=atoi(getenv("TIES"));
        s->solve(argv[2]);
    }catch(const exception& e){cerr<<e.what()<<endl;return 2;}
}
#endif
