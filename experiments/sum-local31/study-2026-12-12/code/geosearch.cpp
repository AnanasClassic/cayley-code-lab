// C++17 search on H. Prepared from the general solver using geogen.py.
#define UNIFIED_LIBRARY
#define COSTRECORDS_LIBRARY
#define TILES_LIBRARY
#define FOLD_LIBRARY

// ===== unified.cpp =====
// Input-only search on an arbitrary parity-check presentation.
// Connected components, low-degree checks and projection widths are derived from H.
#define LANES_LIBRARY

// ===== lanes.cpp =====
// Compare projections of 64, 96 or 128 bits; store pair addresses separately.
// Unoccupied slots contain the last entry written there. Reconstruct the
// current-basis word for every candidate, including stale index pairs.
#define RESERVOIR_LIBRARY

// ===== reservoir.cpp =====
// Generic minimum-weight search with parity-biased pivots and bounded per-prefix lists.
// Input is a binary H, without family labels, targets or example words.
#define TEMPER_LIBRARY

// ===== temper.cpp =====
// Single-pivot kernels on a sparse presentation. Pair energy is in units of one shared check.
// centre=100 removes degree components, tilt adds a column-degree penalty in units of .01.
#define SOLVER_LIBRARY

// ===== wide.cpp =====
// Finite-length binary minimum-weight search. Single-threaded C++17.
// An experimental sweep over two lists in a systematic basis.
// Hit only after the actual codeword has been reconstructed and checked.

// ===== wide.hpp =====
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <random>
#include <stdexcept>
#include <string>
#include <vector>
#include <time.h>
using namespace std;
using U=uint64_t;
inline double now(){
    timespec t{}; clock_gettime(CLOCK_MONOTONIC,&t);
    return double(t.tv_sec)+double(t.tv_nsec)*1.e-9;
}
inline int pop(U x){return __builtin_popcountll(x);}
inline int bin(int n){return n*(n-1)/2;}
constexpr int N=1024;
struct Bits{
    U w[16]{};
    bool at(int i)const{return (w[i>>6]>>(i&63))&1;}
    void flip(int i){w[i>>6]^=U(1)<<(i&63);}
    int wt()const{int s=0;for(U u:w)s+=pop(u);return s;}
    U slice(int i)const{
        int b=i>>6,s=i&63;
        return s?((w[b]>>s)|(w[(b+1)&15]<<(64-s))):w[b];
    }
    void add(const Bits& y){for(int i=0;i<16;i++)w[i]^=y.w[i];}
    bool odd(const Bits& y)const{U s=0;for(int i=0;i<16;i++)s^=w[i]&y.w[i];return pop(s)&1;}
};
struct Code{
    int n=0,r=0,k=0,best=0,tie_limit=0;
    vector<Bits> h;
    Bits a[N]; // A indexed by free column, systematic coordinates
    int f[N]{},p[N]{};
    mt19937_64 moves,windows;
    double start,limit;
    long long bases=0,swaps=0,checks=0,queries=0,inserts=0,quick=0,seen=0;
    string phase="search";
    int count1=0,count2=0,count4=0;
    Code(const Code& parent,std::nullptr_t) : Code(parent) {}
    Code(string file,U seed,double t,double budget):moves(seed),windows(0x5168d91276ULL^seed),start(t),limit(budget){
        ifstream input(file);
        string s;
        while(input>>s){
            if(!n)n=s.size();
            if(n>N || n!=int(s.size()) || s.find_first_not_of("01")!=string::npos)throw runtime_error("invalid H");
            Bits b;for(int i=0;i<n;i++)if(s[i]=='1')b.flip(i);
            h.push_back(b);
        }
        if(!n)throw runtime_error("empty matrix");
        best=n+1;restart();
    }
    void restart(){
        int v[N];iota(v,v+n,0);shuffle(v,v+n,moves);
        vector<Bits> rows=h;
        r=k=0;
        for(int x=0;x<n;x++){
            int c=v[x],i=r;
            while(i<int(rows.size())&&!rows[i].at(c))i++;
            if(i==int(rows.size())){f[k++]=c;continue;}
            swap(rows[i],rows[r]);p[r]=c;
            for(int j=0;j<int(rows.size());j++)if(j!=r && rows[j].at(c))rows[j].add(rows[r]);
            r++;
        }
        if(k==0)throw runtime_error("zero code");
        for(int i=0;i<k;i++){
            a[i]=Bits{};
            for(int j=0;j<r;j++)if(rows[j].at(f[i]))a[i].flip(j);
        }
    }
    double elapsed()const{return now()-start;}
    bool timeup()const{return elapsed()>=limit;}
    void verify(const Bits& x,int w)const{
        if(!w||x.wt()!=w)throw logic_error("weight error");
        for(auto &b:h)if(b.odd(x))throw logic_error("syndrome error");
    }
    void output(Bits z,int d,const int* ix,int w){
        if(w>=best && w>tie_limit)return;
        Bits x;
        for(int i=0;i<d;i++)x.flip(f[ix[i]]);
        for(int j=0;j<r;j++)if(z.at(j))x.flip(p[j]);
        verify(x,w);
        double t=elapsed();if(t>=limit)return;
        if(w>=best){
            cout<<"Y "<<t<<" "<<w;
            for(int j=0;j<n;j++)if(x.at(j))cout<<" "<<j+1;
            cout<<"\n";return;
        }
        best=w;
        if(d==1)count1++;
        if(d==2)count2++;
        if(d==4)count4++;
        cout<<"W "<<t<<" "<<w;
        for(int j=0;j<n;j++)if(x.at(j))cout<<" "<<j+1;
        cout<<"\nU "<<t<<" "<<w<<" "<<d<<" "<<bases<<" "<<checks<<" "<<phase<<"\n";
    }
    template<int D> inline int score(const int* ix){
        checks++;
        Bits z=a[ix[0]];
        for(int i=1;i<D;i++)z.add(a[ix[i]]);
        int w=D+z.wt();
        if(w<best || w<=tie_limit)output(z,D,ix,w);
        return w;
    }
    inline int quad(int i,int j,int b,int c){
        int ix[]={i,j,b,c};return score<4>(ix);
    }
    void singles_pairs(bool pairs=true){
        for(int i=0;i<k;i++){
            score<1>(&i);
            if(pairs)for(int j=0;j<i;j++){int ix[]={i,j};score<2>(ix);}
        }
    }
    void change(){
        if(!r)return;
        for(int m=0;m<32;m++){
            int i=moves()%k,j=moves()%r;if(!a[i].at(j))continue;
            // Keep the bit at j, which now encodes the old free position.
            Bits t=a[i];t.flip(j);
            for(int b=0;b<k;b++){
                U mask=U(0)-U(b!=i && a[b].at(j));
                for(int l=0;l<16;l++)a[b].w[l]^=t.w[l]&mask;
            }
            swap(f[i],p[j]);swaps++;break;
        }
    }
    void next(int steps){
        if(bases && bases%2048==0)restart();
        else for(int i=0;i<steps;i++)change();
        bases++;
    }
    void validate_basis(){
        for(int i=0;i<k;i++){
            Bits x;x.flip(f[i]);for(int j=0;j<r;j++)if(a[i].at(j))x.flip(p[j]);
            verify(x,1+a[i].wt());
        }
    }
    void stats(){
        cout<<"S "<<bases<<" "<<swaps<<" "<<checks<<" "<<inserts<<" "<<queries<<" "<<quick<<" "<<seen<<" "<<count1<<" "<<count2<<" "<<count4<<" "<<elapsed()<<"\n";
    }
};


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


struct Temper: Solver{
    using Solver::Solver;
    static constexpr int M=2048,Dmax=32,S=64,SZ=4096;
    int nn[N][Dmax]{},d[N]{},m=0,cnt[M]{},field[N]{},inc[M][Dmax+1]{},len[M]{};
    int beta=0,center=0,tilt=0,restartEvery=0,focus=0,potential=0,board=0;
    double probs[SZ+1]{};
    mt19937_64 rr{0};
    long long proposed=0,legal=0,passed=0;
    void update_counts(){
        fill(cnt,cnt+m,0);
        for(int j=0;j<r;j++)for(int l=0;l<d[p[j]];l++)cnt[nn[p[j]][l]]++;
        for(int c=0;c<m;c++)if(cnt[c]==0||cnt[c]>len[c])throw logic_error("pivot counts");
    }
    void graph(U seed){
        if(h.empty()||h.size()>M||r>1024||r<64||k<8)throw runtime_error("shape");
        m=h.size();rr.seed(seed^148971);
        double avg=0.;
        for(int j=0;j<m;j++){
            len[j]=h[j].wt();if(len[j]<1||len[j]>Dmax)throw runtime_error("row weights");
            avg+=len[j];
        }
        avg/=m;
        // A Bernoulli parity likelihood model, tempered by lambda.
        // center = theta*100, tilt = target number of successes on free columns.
        double theta=center/100.;
        const double jbar=avg*m/n;
        double lambda=beta;
        if(!theta){
            // finite-length heuristic: x with binom(n,x) near 2^r, discounted on sparse graphs
            double l=0.;int w=0;
            while(w<n/2 && l<r*log(2.)){
                w++;l+=log((n-w+1.)/w);
            }
            double fraction=clamp((max(0.,w*clamp((jbar-2.)/3.,.3,1.)-tilt))/r,.075,.3);
            theta=-log1p(-2*fraction);
        }
        const double phi=-log1p(-min(.95,2.*tilt/k));
        if(beta==0)lambda=clamp(.8*pow(2*cosh(theta*jbar/2)/theta,2.),12.,70.);
        for(int j=0;j<m;j++){
            auto g=[&](int t){
                const double logq=-theta*t-phi*(len[j]-t);
                double value=lambda*log1p(exp(logq));
                if(potential==1)value+=t==1?1.5:0.;
                if(potential==2)value+=t==1?-1.:0.;
                if(potential==3)value+=(t==1?.5:0.)+.1*t;
                if(potential==4)value+=.6*t;
                if(potential==5)value-=.6*t;
                if(potential==6)value+=.25*t*(t-1)-t*(double(r-1)/(n-2))*(len[j]-1)/2;
                return int(lround(S*value));
            };
            for(int t=1;t<=len[j];t++)inc[j][t]=g(t)-g(t-1);
        }
        beta=100;
        for(int i=0;i<n;i++){
            int t=0;
            for(int j=0;j<m;j++)if(h[j].at(i)){
                if(t==Dmax)throw runtime_error("column weight");
                nn[i][t++]=j;
            }
            d[i]=t;field[i]=0;
        }
        for(int i=0;i<=SZ;i++)probs[i]=exp(-beta*i/(100.*S));
        update_counts();
    }
    inline double unit(){return double(rr()>>11)*0x1.0p-53;}
    inline int draw(int w){return uniform_int_distribution<int>(0,w-1)(moves);}

    inline int decrease(int v){
        int cost=-field[v];
        for(int u=0;u<d[v];u++){const int j=nn[v][u];cost-=inc[j][cnt[j]--];}
        return cost;
    }
    inline int increase(int v){
        int cost=field[v];
        for(int u=0;u<d[v];u++){const int j=nn[v][u];cost+=inc[j][++cnt[j]];}
        return cost;
    }
    template<int W> inline void exchange(int i,int j){
        ++passed;++swaps;
        Bits t=a[i];t.flip(j);
        for(int l=0;l<k;l++){
            U q=0-U(a[l].at(j));
            for(int u=0;u<W;u++)a[l].w[u]^=q&t.w[u];
        }
        a[i]=t;a[i].flip(j);swap(f[i],p[j]);
    }

    template<int W> inline void walk(){
        if(bases && bases%restartEvery==0){
            restart();update_counts();
        }else for(int c=0;c<steps;c++){
            const int i=draw(k),j=draw(r);
            proposed++;
            if(!a[i].at(j))continue;
            legal++;
            int q=decrease(p[j]);q+=increase(f[i]);
            if(q<0 && unit()>=(-q<=SZ?probs[-q]:exp(beta*q/(100.*S)))){
                decrease(f[i]);increase(p[j]);continue;
            }
            exchange<W>(i,j);
        }
        bases++;
    }
    inline void check4(U record,int t,int l){
        int address=record&65535;if(!address)return;
        int i=rowid[address>>8],j=rowid[address&255],u=rowid[t],v=rowid[l];
        int w=4;const int limbs=(r+63)/64;checks++;
        for(int b=0;b<limbs;b++)w+=pop(a[i].w[b]^a[j].w[b]^a[u].w[b]^a[v].w[b]);
        if(w<best||w<=tie_limit){
            int ids[]={i,j,u,v};
            Bits z=a[i];z.add(a[j]);z.add(a[u]);z.add(a[v]);output(z,4,ids,w);
        }
    }
    inline int offset(){
        int limit=max(1,r-63),off=windows()%limit;
        if(!(focus&6))return off;
        int high=-1;
        for(int t=0;t<6;t++){
            int p=windows()%limit;
            U lo=0,hi=~U(0);
            for(int i=0;i<8;i++){
                U x=a[(windows()>>16)%k].slice(p);
                lo|=x;hi&=x;
            }
            U q=lo^hi;
            int e=pop(q&mask)*8+(focus&4?64-pop(q):pop(q));
            if(e>high)high=e,off=p;
        }
        return off;
    }
    template<int LG> inline void projection(){
        constexpr int G=1<<LG;
        int start=(focus&1)?windows()%k:0;
        if(focus&1)for(int j=0;j<k;j++){rowid[j]=start;if(++start==k)start=0;}
        int off=offset();
        for(int j=0;j<k;j++){
            U x=a[rowid[j]].slice(off),u=x&~U(65535);
            if constexpr(LG>0)u=(u&~(U(G-1)<<16))|((x&(G-1))<<16);
            sig[j]=u|(x&mask);
        }
        memset(table,0,B*sizeof(U));
        for(int i=1;i<L;i++)for(int j=0;j<i;j++){
            U x=sig[i]^sig[j];
            table[x&mask]=(x&~U(65535))|U((i<<8)|j);
        }
        for(int j=L+1;j<k;j++){
            U x=sig[j];
            for(int i=L;i<j;i++){
                U s=x^sig[i];U* row=table+((s&mask)&~U(G-1));
#if defined(__AVX512VPOPCNTDQ__) && !defined(SCALAR)
                if constexpr(G==8){
                    __m512i diff=_mm512_xor_si512(_mm512_set1_epi64(s),_mm512_load_si512(row));
                    __m512i pc=_mm512_popcnt_epi64(_mm512_srli_epi64(diff,16));
                    unsigned u=_mm512_cmp_epu64_mask(pc,_mm512_set1_epi64(tau),_MM_CMPINT_LE);
                    while(u){int position=__builtin_ctz(u);u&=u-1;check4(row[position],j,i);}
                    continue;
                }
#endif
                for(int l=0;l<G;l++)if(__builtin_expect(pop((s^row[l])>>16)<=tau,0))check4(row[l],j,i);
            }
        }
        inserts+=bin(L);queries+=bin(k-L);quick+=1LL*G*bin(k-L);
    }

    void execute(string opts,U seed){
        replace(opts.begin(),opts.end(),'-',' ');
        istringstream opt(opts);string name;
        opt>>name>>beta>>center>>tilt>>steps>>focus>>tau>>restartEvery>>potential;
        if(!opt||center<0||center>300||tilt<0||tilt>2000||beta<0||beta>300||steps<1||steps>512||restartEvery<1||potential<0||potential>6)throw runtime_error("bad mode");
        opt>>width>>split;
        if(name=="xa")board=0;else if(name=="xd")board=3;else throw runtime_error("name");
        graph(seed);choose(board);singles_pairs();
        while(!timeup()&&bases<budget_bases&&best>1){
            if(r<=128)walk<2>();else if(r<=256)walk<4>();else if(r<=512)walk<8>();else walk<16>();
            if(focus&8)singles_pairs(false);
            if((focus&16) && bases%8==0)singles_pairs();
            if(board)projection<3>();else projection<0>();
            if(check){
                validate_basis();
                int save[M];
                copy(cnt,cnt+m,save);update_counts();
                if(!equal(cnt,cnt+m,save))throw logic_error("count");
            }
        }
        stats();cout<<"B "<<proposed<<" "<<legal<<" "<<passed<<"\n";
    }
};
#ifndef TEMPER_LIBRARY
int main(int argc,char** argv){
    try{
        if(argc<5)throw runtime_error("temper H method seed seconds [origin] [rounds]");
        double origin=argc>=6?stod(argv[5]):now();U seed=stoull(argv[3]);double limit=stod(argv[4]);
        if(!isfinite(limit)||limit<=0.)throw runtime_error("budget must be finite and positive");
        cout<<setprecision(12);
        unique_ptr<Temper> s(new Temper(argv[1],seed,origin,limit));
        if(argc>=7&&stoll(argv[6]))s->budget_bases=stoll(argv[6]);
        if(getenv("TIES"))s->tie_limit=atoi(getenv("TIES"));
        s->execute(argv[2],seed);
    }catch(const exception& e){cerr<<e.what()<<endl;return 2;}
}

#endif


struct Reservoir:Temper {
    using Temper::Temper;
    // At most 2^16 entries, all from the current basis.
    alignas(64) uint16_t curs[65536]{};
    int bands=0,mode=0,bias=0,ratio=100,way=0,depth=0,shuffleRate=0;
    bool biased=false;
    long long watched=0,occupied=0,unique_seen=0;
    bool density(){
        // Dense checks have exponentially small parity contrast at nonzero activity.
        // Selection of a check presentation affects the proposal only, never acceptance of a word.
        if(r<64||k<8||h.size()>M||bias==0)return false;
        int deg[N]{};
        for(auto& row:h){
            if(row.wt()<1||row.wt()>32)return false;
            for(int i=0;i<n;i++)if(row.at(i) && ++deg[i]>32)return false;
        }
        return true;
    }
    template<int D> inline void advance_b(){
        if(biased)walk<D>();
        else{
            if(restartEvery && bases && bases%restartEvery==0)restart();
            else for(int t=0;t<steps;t++)Solver::exchange<D>();
            ++bases;
        }
    }
    template<int D> inline void candidate(U record,int ii,int jj){
        int address=record&65535;if(!address)return;
        int i=rowid[address>>8],j=rowid[address&255],u=rowid[ii],v=rowid[jj];
        int w=4;checks++;
        for(int b=0;b<D;b++)w+=pop(a[i].w[b]^a[j].w[b]^a[u].w[b]^a[v].w[b]);
        if(w<best||w<=tie_limit){
            int ids[]={i,j,u,v};
            Bits z=a[i];z.add(a[j]);z.add(a[u]);z.add(a[v]);output(z,4,ids,w);
        }
    }
    template<int D,int LG> inline void read(U s,int i,int j){
        constexpr int G=1<<LG;
        U* row=table+((s&mask)&~U(G-1));
#if defined(__AVX512VPOPCNTDQ__) && !defined(SCALAR)
        if constexpr(G>=8){
            const auto v=_mm512_set1_epi64(s),lim=_mm512_set1_epi64(tau);
            unsigned matches=0;
            for(int b=0;b<G;b+=8){
                __m512i diff=_mm512_xor_si512(v,_mm512_load_si512(row+b));
                __m512i pc=_mm512_popcnt_epi64(_mm512_srli_epi64(diff,16));
                matches|=unsigned(_mm512_cmp_epu64_mask(pc,lim,_MM_CMPINT_LE))<<b;
            }
            while(matches){int p=__builtin_ctz(matches);matches&=matches-1;candidate<D>(row[p],i,j);}
            return;
        }
#endif
        for(int l=0;l<G;l++)if(__builtin_expect(pop((s^row[l])>>16)<=tau,0))candidate<D>(row[l],i,j);
    }
    template<int D,int LG> inline void kernel(){
        constexpr int G=1<<LG;
        int start=(focus&1)?windows()%k:0;
        if(focus&1)for(int j=0;j<k;j++){rowid[j]=start;if(++start==k)start=0;}
        const int off=offset();
        for(int j=0;j<k;j++){
            U x=a[rowid[j]].slice(off),u=x&~U(65535);
            if constexpr(LG>0)u=(u&~(U(G-1)<<16))|((x&(G-1))<<16);
            sig[j]=u|(x&mask);
        }
        memset(table,0,B*sizeof(U));
        if(mode)memset(curs,0,(B>>LG)*sizeof(uint16_t));
        if(mode==0){
            for(int i=1;i<L;i++)for(int j=0;j<i;j++){
                U x=sig[i]^sig[j];
                table[x&mask]=(x&~U(65535))|U((i<<8)|j);
            }
        }else{
            for(int i=1;i<L;i++){
                U x=sig[i];
                for(int j=0;j<i;j++){
                    U t=x^sig[j];int a=(t&mask)>>LG;
                    int l=curs[a]++&(G-1);
                    table[(a<<LG)|l]=(t&~U(65535))|U((i<<8)|j);
                }
            }
        }
        if(check||(focus&32)){
            watched+=bin(L);
            for(int i=0;i<B;i++)occupied+=bool(table[i]);
        }
        for(int i=L+1;i<k;i++){
            U x=sig[i];
            for(int j=L;j<i;j++)read<D,LG>(x^sig[j],i,j);
        }
        inserts+=bin(L);queries+=bin(k-L);quick+=1LL*G*bin(k-L);
    }
    template<int D> inline void repeat(){
        while(!timeup() && bases<budget_bases && best>1){
            advance_b<D>();
            if(focus&8)singles_pairs(false);
            if(focus&16 && !(bases&7))singles_pairs();
            switch(way){
                case 0:kernel<D,0>();break;
                case 2:kernel<D,2>();break;
                case 3:kernel<D,3>();break;
                case 4:kernel<D,4>();break;
                case 5:kernel<D,5>();break;
                default:throw runtime_error("lanes");
            }
            if(check)validate_basis();
        }
    }
    void go(string opts,U seed){
        replace(opts.begin(),opts.end(),'-',' ');
        istringstream opt(opts);string name;
        // g-fill-log2(lanes)-tau-steps-bias-focus-relative_table_size-split-restart
        opt>>name>>mode>>way>>tau>>steps>>bias>>focus>>ratio>>split>>restartEvery;
        if(!opt||name!="g"||mode<0||mode>1||way<0||way>5||way==1||bias<0||bias>150||ratio<5||ratio>800||steps<1||steps>512||restartEvery<0)throw runtime_error("bad mode");
        biased=density();
        if(biased){
            beta=bias;center=45;tilt=0;potential=0;
            steps=steps<=16?steps*32:steps;
            if(!restartEvery)restartEvery=2048;
            graph(seed);
        }
        width=clamp(int(round(log2(max(1,bin(min(256,k*split/100)))*ratio/100.))),max(6,way),16);
        choose(way);singles_pairs();
        if(r<64 || k<8)throw runtime_error("small shape");
        if(r<=128)repeat<2>();else if(r<=256)repeat<4>();else if(r<=512)repeat<8>();else repeat<16>();
        stats();
        cout<<"F main "<<biased<<" "<<steps<<" "<<width<<" "<<tau<<" "<<watched<<" "<<occupied<<" "<<passed<<"\n";
    }
};
#ifndef RESERVOIR_LIBRARY
int main(int argc,char** argv){
    try{
        if(argc<5)throw runtime_error("reservoir H method seed seconds [origin] [rounds]");
        double origin=argc>=6?stod(argv[5]):now();U seed=stoull(argv[3]);double limit=stod(argv[4]);
        if(!isfinite(limit)||limit<=0.)throw runtime_error("budget must be finite and positive");
        cout<<setprecision(12);
        unique_ptr<Reservoir> s(new Reservoir(argv[1],seed,origin,limit));
        if(argc>=7&&stoll(argv[6]))s->budget_bases=stoll(argv[6]);
        if(getenv("TIES"))s->tie_limit=atoi(getenv("TIES"));
        s->go(argv[2],seed);
    }catch(const exception& e){cerr<<e.what()<<endl;return 2;}
}
#endif


struct Lanes:Reservoir{
    using Reservoir::Reservoir;
    alignas(64) U more[TableSize]{};
    alignas(64) uint16_t ids[TableSize]{};
    alignas(64) U high[N]{},index[N]{};
    int softbits=64,pref=0,actual=64;
    template<int D,int LG,bool Wide>inline void list(){
        constexpr int G=1<<LG;
        int start=(pref&1)?windows()%k:0;
        if(pref&1)for(int j=0;j<k;j++){rowid[j]=start;if(++start==k)start=0;}
        // Hard prefix and the extra slot selector precede the soft interval.
        int off=windows()%max(1,r-width-actual+1);
        for(int j=0;j<k;j++){
            const Bits &v=a[rowid[j]];
            U x=v.slice(off);index[j]=x&mask;
            U y=v.slice(off+width);
            if(actual<64)y&=(U(1)<<actual)-1;
            sig[j]=y;
            if constexpr(Wide){
                high[j]=actual<=64?0:v.slice(off+width+64)&(~U(0)>>(128-actual));
            }
        }
        if(pref&2)memset(ids,0,B*sizeof(uint16_t));
        if(mode)memset(curs,0,(B>>LG)*sizeof(uint16_t));
        if(!mode){
            for(int i=1;i<L;i++){
                U x=index[i],y=sig[i],z=0;
                if constexpr(Wide)z=high[i];
                for(int j=0;j<i;j++){
                    int slot=x^index[j];
                    table[slot]=y^sig[j];
                    if constexpr(Wide)more[slot]=z^high[j];
                    ids[slot]=(i<<8)|j;
                }
            }
        }else for(int i=1;i<L;i++){
            U x=index[i],y=sig[i],z=0;
            if constexpr(Wide)z=high[i];
            for(int j=0;j<i;j++){
                int c=(x^index[j])>>LG,slot=(c<<LG)|(curs[c]++&(G-1));
                table[slot]=y^sig[j];
                if constexpr(Wide)more[slot]=z^high[j];
                ids[slot]=(i<<8)|j;
            }
        }
        if(check||(pref&32)){
            watched+=bin(L);
            for(int i=0;i<B;i++)occupied+=bool(ids[i]);
        }
        for(int i=L+1;i<k;i++){
            U x=index[i],y=sig[i],z=0;
            if constexpr(Wide)z=high[i];
            for(int j=L;j<i;j++){
                int s=(x^index[j])&~(G-1);
                U y1=y^sig[j],z1=0;
                if constexpr(Wide)z1=z^high[j];
#if defined(__AVX512VPOPCNTDQ__) && !defined(SCALAR)
                if constexpr(G>=8){
                    unsigned hits=0;
                    for(int t=0;t<G;t+=8){
                        auto v=_mm512_popcnt_epi64(_mm512_xor_si512(_mm512_set1_epi64(y1),_mm512_load_si512(table+s+t)));
                        if constexpr(Wide)v=_mm512_add_epi64(v,_mm512_popcnt_epi64(_mm512_xor_si512(_mm512_set1_epi64(z1),_mm512_load_si512(more+s+t))));
                        hits|=unsigned(_mm512_cmp_epu64_mask(v,_mm512_set1_epi64(tau),_MM_CMPINT_LE))<<t;
                    }
                    while(hits){int f=__builtin_ctz(hits);hits&=hits-1;candidate<D>(ids[s+f],i,j);}
                    continue;
                }
#endif
                for(int t=0;t<G;t++){
                    int pc=pop(y1^table[s+t]);
                    if constexpr(Wide)pc+=pop(z1^more[s+t]);
                    if(__builtin_expect(pc<=tau,0))candidate<D>(ids[s+t],i,j);
                }
            }
        }
        inserts+=bin(L);queries+=bin(k-L);quick+=1LL*G*bin(k-L);
    }
    template<int D>void lane_trial(){
        while(!timeup()&&bases<budget_bases&&best>1){
            advance_b<D>();
            if(way==3){
                if(actual<=64)list<D,3,false>();else list<D,3,true>();
            }else if(way==4){
                if(actual<=64)list<D,4,false>();else list<D,4,true>();
            }else if(way==2)list<D,2,false>();
            else throw runtime_error("lanes parameter");
            if(check)validate_basis();
        }
    }
    void lane(string opts){
        replace(opts.begin(),opts.end(),'-',' ');
        istringstream opt(opts);string name;
        opt>>name>>mode>>way>>tau>>steps>>ratio>>split>>softbits>>pref;
        if(!opt||name!="l"||mode<0||mode>1||way<2||way>4||ratio<5||ratio>800||steps<1||steps>512||softbits<64||softbits>128||r<64||k<8)throw runtime_error("parameters");
        width=clamp(int(round(log2(max(1,bin(min(256,k*split/100)))*ratio/100.))),max(6,way),16);
        actual=min(softbits,r-width);if(way==2)actual=min(actual,64);
        tau=clamp(int(round(actual*.5+(tau-.5*softbits)*sqrt(double(actual)/softbits))),1,48);
        choose(way);singles_pairs();
        restartEvery=2048;
        memset(table,0,sizeof(table));
        if(r<=128)lane_trial<2>();else if(r<=256)lane_trial<4>();else if(r<=512)lane_trial<8>();else lane_trial<16>();
        stats();
        cout<<"F main "<<mode<<" "<<steps<<" "<<width<<" "<<tau<<" "<<watched<<" "<<occupied<<" "<<actual<<"\n";
    }
};
#ifndef LANES_LIBRARY
int main(int argc,char**argv){
    try{
        if(argc<5)throw runtime_error("lanes H method seed seconds [origin] [rounds]");
        double origin=argc>=6?stod(argv[5]):now();U seed=stoull(argv[3]);double limit=stod(argv[4]);
        if(!isfinite(limit)||limit<=0.)throw runtime_error("invalid budget");
        cout<<setprecision(12);
        unique_ptr<Lanes> s(new Lanes(argv[1],seed,origin,limit));
        if(argc>=7&&stoll(argv[6]))s->budget_bases=stoll(argv[6]);
        s->lane(argv[2]);
    }catch(const exception& e){cerr<<e.what()<<endl;return 2;}
}
#endif



// ===== reveal.hpp =====
// Recover a small-row regular presentation of the same binary linear code.
// Only low-weight sums of actual row-basis vectors enter the collection.
// Full row-space equality, including rank, is checked before use.

#include <memory>
#include <array>
#include <set>
#include <map>
#include <chrono>
#include <cstring>

struct Reveal {
    int rank=0,n=0,m=0,steps=0,order=0,width=0,degree=0;
    int score[N]{},hits[17]{},cap=0;
    using Key=array<U,16>;
    struct Bundle {
        set<Key> keys;
        vector<Bits> rows;
        int col[N]{};
        int maximum=0;
        void add(const Bits& q,int n) {
            Key a;
            copy(q.w,q.w+16,a.begin());
            if(!keys.insert(a).second)return;
            rows.push_back(q);
            for(int i=0;i<n;i++)if(q.at(i))maximum=max(maximum,++col[i]);
        }
    };
    Bundle found[17];
    mt19937_64 rnd;
    vector<Bits> original;
    Reveal(const vector<Bits>& h,int length,U seed):n(length),m(h.size()),rnd(seed),original(h){}
    static int eliminate(vector<Bits>& h,int n,const int *permutation){
        int r=0;
        for(int p=0;p<n;p++){
            int c=permutation?permutation[p]:p;
            int first=r;
            while(first<int(h.size())&&!h[first].at(c))first++;
            if(first==int(h.size()))continue;
            swap(h[first],h[r]);
            const auto v=h[r];
            for(int j=0;j<int(h.size());j++)if(j!=r && h[j].at(c))h[j].add(v);
            r++;
        }
        h.resize(r);return r;
    }
    static bool equal_basis(vector<Bits> h,const vector<Bits>& other,int n){
        if(eliminate(h,n,nullptr)!=int(other.size()))return false;
        for(int j=0;j<int(h.size());j++)
            if(!equal(h[j].w,h[j].w+16,other[j].w))return false;
        return true;
    }
    template<int D> void take(const vector<Bits>& h) {
        for(int i=0;i<rank;i++){
            int k=h[i].wt();
            if(k>=2 && k<=cap)found[k].add(h[i],n);
            for(int j=0;j<i;j++){
                int w=0;
                for(int l=0;l<D;l++)w+=pop(h[i].w[l]^h[j].w[l]);
                if(w>=2&&w<=cap){
                    Bits z=h[i];z.add(h[j]);found[w].add(z,n);
                }
            }
        }
    }
    int select(){
        int cut=0,best=0;
        for(int L=2;L<=cap;L++){
            const auto& g=found[L];
            int a=g.rows.size();
            int J=(L*rank+n-1)/n;
            if(J<2||J>6||J*n%L||J*n/L>2048||g.maximum>J||a>J*n/L)continue;
            if(a==J*n/L){
                if(!all_of(g.col,g.col+n,[J](int w){return w==J;}))continue;
                if(equal_basis(g.rows,original,n)){
                    degree=J;width=L;
                    return -1;
                }
            }else if(a>best && a>=3){best=a;cut=L;}
        }
        return cut;
    }
    bool run(double deadline,int style,int max_rounds=96,int max_weight=16){
        cap=max_weight;
        if(n<32||n>N||!m)return false;
        rank=eliminate(original,n,nullptr);
        if(rank<16||rank>512||rank==n||!rank)return false;
        int target=0;
        int perm[N];iota(perm,perm+n,0);
        for(int j=0;j<max_rounds && now()<deadline;j++){
            shuffle(perm,perm+n,rnd);
            if(style && target && (style==2||j%4!=3)){
                auto &g=found[target];
                for(int i=0;i<n;i++)score[i]=g.col[i];
                stable_sort(perm,perm+n,[this](int a,int b){return score[a]>score[b];});
            }
            vector<Bits> h=original;
            if(eliminate(h,n,perm)!=rank)throw logic_error("inconsistent rank");
            if(n<=256)take<4>(h);else if(n<=512)take<8>(h);
            else if(n<=768)take<12>(h);else take<16>(h);
            ++steps;
            target=select();
            if(target<0)return true;
            if(steps>=3&&!target)return false;
        }
        return false;
    }
};


#include <map>
struct Settings{
    // u-dense-sparse-lambda-refresh-neg-order-steps-hints-split-mode
    int dense=1,sparse=2,lambda=50,refresh=0,neg=4,order=0,attempts=128,hints=0,structural=3,variant=0;
    explicit Settings(string name){
        replace(name.begin(),name.end(),'-',' ');
        istringstream opt(name);string m;
        opt>>m>>dense>>sparse>>lambda>>refresh>>neg>>order>>attempts>>hints>>structural>>variant;
        if(!opt||m!="u"||dense<0||dense>5||sparse<0||sparse>5||lambda<0||lambda>150||
           refresh<0||neg<0||neg>32||order<0||order>1||attempts<1||attempts>512||hints<0||hints>15||
           structural<0||structural>3||variant<0||variant>40)throw runtime_error("invalid unified parameters");
    }
};
struct Unified: Lanes{
    using Lanes::Lanes;

// ===== network.inc =====
    vector<vector<int>> edges;
    vector<int> variable;
    vector<float> msg,next_msg;
    float prior[N],posterior[N];
    int cycles=8,neg=3,passes=1,qual=0;
    void network(){
        for(auto &row:h){
            vector<int> e;
            for(int j=0;j<n;j++)if(row.at(j)){e.push_back(variable.size());variable.push_back(j);}
            if(e.size()<2)throw runtime_error("impulse requires at least two columns per row");
            edges.push_back(e);
        }
        msg.resize(variable.size());next_msg.resize(variable.size());
    }
    void bp(int* ids){
        iota(ids,ids+n,0);shuffle(ids,ids+n,moves);
        uniform_real_distribution<float> noise(-.42f,.42f);
        for(int i=0;i<n;i++)prior[i]=1.f+noise(moves);
        for(int j=0;j<neg;j++)prior[ids[j]]=j?(-4.f+noise(moves)):-25.f;
        fill(msg.begin(),msg.end(),0.f);
        copy(prior,prior+n,posterior);
        for(int t=0;t<cycles;t++){
            for(const auto& row:edges){
                float a=1000.f,b=1000.f;int minid=-1;unsigned sign=0;
                for(int e:row){
                    float q=posterior[variable[e]]-msg[e];sign^=unsigned(q<0);
                    float v=fabs(q);
                    if(v<a){b=a;a=v;minid=e;}else if(v<b)b=v;
                }
                for(int e:row){
                    float q=posterior[variable[e]]-msg[e];
                    float v=(e==minid?b:a);
                    float s=(sign^unsigned(q<0))?-v:v;
                    next_msg[e]=.25f*msg[e]+.75f*.78f*clamp(s,-8.f,8.f);
                }
            }
            msg.swap(next_msg);
            copy(prior,prior+n,posterior);
            for(size_t e=0;e<variable.size();e++)posterior[variable[e]]+=msg[e];
        }
        sort(ids,ids+n,[&](int a,int b){
            float x=posterior[a],y=posterior[b];
            return qual==1?x<y:fabs(x)<fabs(y);
        });
    }
    void basis_from(const int* ids){
        vector<Bits> rows=h;r=k=0;
        for(int x=0;x<n;x++){
            int c=ids[x],i=r;
            while(i<int(rows.size())&&!rows[i].at(c))i++;
            if(i==int(rows.size())){f[k++]=c;continue;}
            swap(rows[i],rows[r]);p[r]=c;
            for(int j=0;j<int(rows.size());j++)if(j!=r && rows[j].at(c))rows[j].add(rows[r]);
            r++;
        }
        for(int i=0;i<k;i++){
            a[i]=Bits{};
            for(int j=0;j<r;j++)if(rows[j].at(f[i]))a[i].flip(j);
        }
        ++bases;
    }
    void perturbations(){
        bool take[N]{};Bits v;int count=0;
        for(int i=0;i<k;i++)if(posterior[f[i]]<0){take[i]=true;v.add(a[i]);++count;}
        auto visit_trial=[&](Bits z,int w,int i,int j){
            if(w<=0)return;
            int value=w+z.wt();checks++;
            if(value<best){
                int y[N],t=0;
                for(int u=0;u<k;u++)if(take[u]^bool(i==u)^bool(j==u))y[t++]=u;
                if(t!=w)throw logic_error("inconsistent free weight");
                output(z,w,y,value);
            }
        };
        if(!count)return;
        visit_trial(v,count,-1,-1);
        for(int i=0;i<k;i++){
            Bits t=v;t.add(a[i]);int u=count+(take[i]?-1:1);
            visit_trial(t,u,i,-1);
            for(int j=0;j<i;j++){
                Bits y=t;y.add(a[j]);visit_trial(y,u+(take[j]?-1:1),i,j);
            }
        }
    }


    bool sparse=false,restore=false;
    int refresh=0,kind=1,usedbp=0,recognition=0;
    double mean_degree=0.;
    vector<vector<int>> blocks(){
        int parent[N];iota(parent,parent+n,0);
        auto root=[&](int i){while(i!=parent[i]){parent[i]=parent[parent[i]];i=parent[i];}return i;};
        // Each systematic generator is supported in one component. Their
        // spans have disjoint support and together generate the entire code.
        for(int i=0;i<k;i++)for(int j=0;j<r;j++)if(a[i].at(j))parent[root(f[i])]=root(p[j]);
        map<int,vector<int>> groups;
        for(int i=0;i<k;i++)groups[root(f[i])]={};
        for(int i=0;i<n;i++)if(groups.count(root(i)))groups[root(i)].push_back(i);
        vector<vector<int>> out;for(auto&r:groups)out.push_back(r.second);
        return out;
    }
    void restrict_to(const vector<int>&s,const vector<Bits>&data){
        h.clear();n=int(s.size());best=n+1;
        for(auto&row:data){
            Bits q;for(int j=0;j<n;j++)if(row.at(s[j]))q.flip(j);
            if(q.wt())h.push_back(q);
        }
        restart();
    }
    void classify(const Settings&opt,U seed){
        h.erase(remove_if(h.begin(),h.end(),[](auto&x){return x.wt()==0;}),h.end());
        bias=1;
        sparse=density();
        if((opt.structural&1)&&!sparse&&r>=64&&k>=40&&r<=512&&n>=180&&limit-elapsed()>.05){
            Reveal rec(h,n,seed^461927183u);
            double remain=limit-elapsed();
            restore=rec.run(now()+min(.28,.11*remain),1,96,16);
            recognition=rec.steps;
            if(restore){
                h=rec.found[rec.width].rows;sparse=density();
                if(check)validate_basis();
            }
        }
        for(const auto&v:h)mean_degree+=v.wt();
        mean_degree/=n;
    }
    void configure(const Settings&opt,U seed){
        kind=sparse?opt.sparse:opt.dense;
        bias=sparse?opt.lambda:0;biased=bias>0;
        refresh=sparse?opt.refresh:0;qual=opt.order;neg=min(n,opt.neg);cycles=10;
        bool low=mean_degree<=3.25;
        if(sparse){
            if(opt.hints&1){
                if(low){refresh=1;neg=4;qual=0;}
                else if(!(opt.hints&2))refresh=0;
            }
            if(opt.hints&4){
                if(low)refresh=max(refresh,1);
                else refresh=0;
            }
            if(opt.hints&8)bias=mean_degree>5.1?35:bias;
        }
        if(refresh&&any_of(h.begin(),h.end(),[](auto&u){return u.wt()<2;}))refresh=0;
        if(refresh)network();
        if(refresh==1)biased=false;
        steps=biased?opt.attempts:4;
        if(biased){
            beta=bias;center=45;tilt=0;potential=0;
            Temper::graph(seed);
        }
        restartEvery=2048;pref=focus=sparse?1:0;
        mode=1;split=50;
        int left=min(256,k/2);
        width=clamp(int(round(log2(max(1,bin(left))))),6,16);
        way=(kind==1||kind==4)?4:kind==5?0:3;
        softbits=kind==4?96:64;
        if(kind==0||kind==2||kind==5)tau=sparse?12:14;
        else tau=(kind==4?34:20)-(sparse?2:0);
        if(opt.variant==1)tau-=2;
        if(opt.variant==2)tau+=1;
        if(opt.variant==3){tau-=1;pref=focus=1;}
        if(opt.variant==4)mode=0;
        if(opt.variant>=8&&opt.variant<=32)tau=opt.variant;
        actual=min(softbits,r-width);
        if(actual<softbits&&(kind==1||kind==3||kind==4)){
            tau=clamp(int(round(actual*.5+(tau-.5*softbits)*sqrt(double(actual)/softbits))),1,48);
        }
        choose(way);memset(table,0,sizeof(table));
    }
    void impulse(){
        int t[N];
        bp(t);basis_from(t);
        if(check)validate_basis();
        perturbations();singles_pairs();
        if(refresh!=1){
            for(int i=1;i<k;i++){
                int j=windows()%(i+1);swap(a[i],a[j]);swap(f[i],f[j]);
            }
        }
        if(biased)update_counts();
        usedbp++;
    }
    template<int D>void iterate(){
        while(!timeup()&&bases<budget_bases&&best>1){
            if(refresh && bases%refresh==0){
                impulse();
                if(refresh==1)continue;
            }else advance_b<D>();
            if(check)validate_basis();
            switch(kind){
                case 0:sweep<3>();break;
                case 1:list<D,4,false>();break;
                case 2:kernel<D,3>();break;
                case 3:list<D,3,false>();break;
                case 4:
                    if(actual<=64)list<D,4,false>();
                    else list<D,4,true>();
                    break;
                case 5:kernel<D,0>();break;
            }
        }
    }
    void go(const Settings&opt,U seed){
        singles_pairs();
        if(r<64||k<8){
            while(!timeup()&&bases<budget_bases&&best>1){
                next(3);singles_pairs();
                if(k<=20&&bases>1)break;
            }
            return;
        }
        classify(opt,seed);
        if(best>1&&!timeup())configure(opt,seed);
        if(timeup()||best<=1)return;
        if(r<=128)iterate<2>();else if(r<=256)iterate<4>();else if(r<=512)iterate<8>();else iterate<16>();
    }
    void metrics(){
        cout<<"F u "<<sparse<<" "<<restore<<" "<<recognition<<" "<<mean_degree<<" "<<usedbp<<" "<<kind<<" "<<bias<<" "<<steps<<" "<<refresh<<" "<<tau<<" "<<width<<" "<<passed<<"\n";
    }
    void search(const string&file,const Settings&opt,U seed){
        auto parts=opt.structural&2?blocks():vector<vector<int>>{};
        if(parts.size()<=1){
            go(opt,seed);metrics();stats();return;
        }
        // Divide the common wall clock once and reassemble on the original H.
        double share=(limit-elapsed())/parts.size(),ends=elapsed();
        for(size_t j=0;j<parts.size()&&!timeup()&&best>1;j++){
            auto &s=parts[j];
            U u=seed+0x9e3779b97f4a7c15ULL*(j+1);
            auto v=make_unique<Unified>(file,u,start,(j+1==parts.size()?limit:ends+share*(j+1)));
            v->restrict_to(s,h);
            ostringstream buf;buf<<setprecision(12);
            auto old=cout.rdbuf(buf.rdbuf());
            try{v->go(opt,u);}catch(...){cout.rdbuf(old);throw;}
            cout.rdbuf(old);
            string line;istringstream input(buf.str());
            while(getline(input,line)){
                if(line.size()<3||line[0]!='W')continue;
                istringstream z(line);char key;double t;int w;
                z>>key>>t>>w;if(w>=best)continue;
                Bits x;
                for(int l=0;l<w;l++){int i;z>>i;x.flip(s.at(i-1));}
                verify(x,w);best=w;
                cout<<"W "<<t<<" "<<w;
                for(int t=0;t<n;t++)if(x.at(t))cout<<" "<<t+1;
                cout<<"\n";
            }
            v->metrics();bases+=v->bases;swaps+=v->swaps;checks+=v->checks;
            inserts+=v->inserts;queries+=v->queries;quick+=v->quick;
        }
        cout<<"F blocks "<<parts.size()<<"\n";
        stats();
    }
};
#ifndef UNIFIED_LIBRARY
int main(int argc,char**argv){
    try{
        if(argc<5)throw runtime_error("unified H parameters seed seconds [origin] [rounds]");
        double origin=argc>=6?stod(argv[5]):now();U seed=stoull(argv[3]);double limit=stod(argv[4]);
        if(!isfinite(limit)||limit<=0.)throw runtime_error("invalid limit");
        cout<<setprecision(12);
        unique_ptr<Unified>s(new Unified(argv[1],seed,origin,limit));
        if(argc>=7&&stoll(argv[6]))s->budget_bases=stoll(argv[6]);
        s->search(argv[1],Settings(argv[2]),seed);
    }catch(const exception&e){cerr<<e.what()<<endl;return 2;}
}
#endif


// ===== costrecords.cpp =====
// Static priors on records for a random residual code with known local checks.
// Keep all information columns. Select whole records by their computable cost.
#define LOCKS_LIBRARY

// ===== protect.cpp =====
// Search three nested subcodes obtained by fixing or sampling information
// coordinates determining a set of small local checks in the original code.
#define BLEND_LIBRARY

// ===== blendmeter.cpp =====
// Compare equal-cardinality neighbourhoods of a binary address.
// All basis operations and all full word checks are those of fair.cpp.

// ===== neighbase.hpp =====
// Matched intervention. Common systematic-basis, pair, filter and scoring loops.
// Modes S and L exactly replay the corresponding historical search trajectories.
// No code parameters, targets or generator labels are given to the solver.
#define LANES_LIBRARY

struct Matched:Lanes{
    using Lanes::Lanes;
    double end_time=0.;
    long long base_goal=0,fast_goal=0,full_goal=0;
    int fifo=0,keep=0,sample=0,packed=0,full=0;
    U path=131745851ull,trace=93871391ull,valid=0;
    inline void hash(U &z,U x){z=(z^x)*0x100000001b3ull;}
    template<int G>inline void prepare(){
        const U offsets=windows();
        // Historical S uses 48 observed bits interleaved with address bits.
        // Common sampling uses the same start even when the soft width changes.
        const int off=offsets%max(1,sample==0?r-63:sample==1?r-width-actual+1:r-width-63);
        const U bitmask=~U(0)>>(64-actual);
        for(int i=0;i<k;i++){
            U x=a[i].slice(off),v;
            if(sample==0)v=((x>>16)&~U(G-1))|(x&U(G-1));
            else if(sample==3){
                constexpr int lg=__builtin_ctz(G);
                v=(x&U(G-1))|((a[i].slice(off+width)<<lg)&bitmask);
            }else v=a[i].slice(off+width)&bitmask;
            index[i]=x&mask;
            sig[i]=v;
        }
        if(check){
            validate_basis();
            for(int i=0;i<k;i++){
                hash(path,f[i]);
                for(int w=0;w<(r+63)/64;w++)hash(path,a[i].w[w]);
            }
            for(int j=0;j<r;j++)hash(path,p[j]);
        }
    }
    template<int G,bool Pack,bool Queue>inline void fill_list(){
        if(!keep){
            if constexpr(Pack)memset(table,0,B*sizeof(U));
            else memset(ids,0,B*sizeof(uint16_t));
        }
        if constexpr(Queue)memset(curs,0,(B/G)*sizeof(uint16_t));
        for(int i=1;i<L;i++){
            const U x=index[i],y=sig[i];
            for(int j=0;j<i;j++){
                int slot=x^index[j];
                if constexpr(Queue){
                    const int group=slot/G;
                    slot=group*G+(curs[group]++&(G-1));
                }
                const int id=(i<<8)|j;
                if constexpr(Pack)table[slot]=((y^sig[j])<<16)|U(id);
                else{table[slot]=y^sig[j];ids[slot]=id;}
            }
        }
    }
    template<int D,bool Pack>inline void hit(int slot,int i,int j){
        const int z=Pack?(table[slot]&65535):ids[slot];
        if(!z)return;
        if(check){
            if(!(0<=(z&255)&&(z&255)<(z>>8)&&(z>>8)<L&&L<=j&&j<i&&i<k))throw logic_error("address");
            hash(trace,((U(i)<<32)|(U(j)<<16)|U(z))^U(bases));
        }
        if(full){
            const int id[4]={z>>8,z&255,i,j};
            score<4>(id);
        }else candidate<D>(z,i,j);
    }
    template<int D,int G,bool Pack>inline void probe(){
        for(int i=L+1;i<k;i++){
            const U x=index[i],y=sig[i];
            for(int j=L;j<i;j++){
                const int s=(x^index[j])&~U(G-1);
                U rhs=y^sig[j];
                if constexpr(Pack)rhs<<=16;
#if defined(__AVX512VPOPCNTDQ__) && !defined(SCALAR)
                U hits=0;
                for(int t=0;t<G;t+=8){
                    __m512i z=_mm512_xor_si512(_mm512_set1_epi64(rhs),_mm512_load_si512(table+s+t));
                    if constexpr(Pack)z=_mm512_srli_epi64(z,16);
                    z=_mm512_popcnt_epi64(z);
                    hits|=U(_mm512_cmp_epu64_mask(z,_mm512_set1_epi64(tau),_MM_CMPINT_LE))<<t;
                }
                while(hits){
                    int t=__builtin_ctzll(hits);hits&=hits-1;hit<D,Pack>(s+t,i,j);
                }
#else
                for(int t=0;t<G;t++){
                    U u=rhs^table[s+t];
                    if constexpr(Pack)u>>=16;
                    if(__builtin_expect(pop(u)<=tau,0))hit<D,Pack>(s+t,i,j);
                }
#endif
            }
        }
    }
    template<int D,int G,bool Pack>void execute(){
        while((elapsed()<end_time || bases<base_goal || quick<fast_goal || checks<full_goal)
              &&bases<budget_bases&&best>1){
            advance_b<D>();
            prepare<G>();
            if(fifo)fill_list<G,Pack,true>();else fill_list<G,Pack,false>();
            if(check){
                for(int i=0;i<B;i++)valid+=Pack?bool(table[i]&65535):bool(ids[i]);
            }
            probe<D,G,Pack>();
            inserts+=bin(L);queries+=bin(k-L);quick+=1LL*G*bin(k-L);
        }
    }
    template<int D,bool Pack>void groups(){
        switch(way){
            case 3:execute<D,8,Pack>();break;
            case 4:execute<D,16,Pack>();break;
            case 5:execute<D,32,Pack>();break;
            case 6:execute<D,64,Pack>();break;
            default:throw runtime_error("group");
        }
    }
    template<int D>void run(){
        if(packed)groups<D,true>();else groups<D,false>();
    }
    void go(string str){
        replace(str.begin(),str.end(),'-',' ');
        istringstream opt(str);string nm;
        opt>>nm>>way>>softbits>>tau>>fifo>>keep>>sample>>packed>>full>>ratio>>steps;
        if(!opt||nm!="m"||r<64||r>512||k<8||k>512||way<3||way>6||softbits<16||
          softbits>64||tau<1||tau>48||(unsigned)fifo>1||(unsigned)keep>1||(unsigned)packed>1||
          (unsigned)full>1||(packed&&softbits>48)||sample<0||sample>3||(sample==0&&softbits!=48)||
          ratio<10||ratio>800||steps<1||steps>512)throw runtime_error("invalid method or shape");
        width=clamp(int(round(log2(max(1,bin(k/2))*ratio/100.))),6,16);
        actual=min(softbits,r-width);
        if(actual!=softbits)tau=clamp(int(round(actual*.5+(tau-.5*softbits)*sqrt(double(actual)/softbits))),1,48);
        choose(way);singles_pairs();
        end_time=limit;
        if(getenv("FLOOR_WORK")&&budget_bases==numeric_limits<long long>::max()){
            const long long chunk=64LL*bin(k-L);
            fast_goal=((400000000+chunk-1)/chunk)*chunk;
            base_goal=fast_goal/(16LL*bin(k-L));
            full_goal=checks+200000;
            limit+=100.;
        }
        restartEvery=2048;
        memset(table,0,sizeof(table));memset(ids,0,sizeof(ids));
        if(r<=128)run<2>();else if(r<=256)run<4>();else run<8>();
        if((bases<base_goal||quick<fast_goal||checks<full_goal)&&best>1)
            throw logic_error("fixed work incomplete");
        stats();
        cout<<"F goals "<<base_goal<<" "<<fast_goal<<" "<<full_goal<<" "<<end_time<<char(10);
        cout<<"F m "<<path<<" "<<trace<<" "<<valid<<" "<<tau<<" "<<B<<" "<<L<<" "<<actual<<"\n";
    }
};


struct Blend: Matched {
    using Matched::Matched;
    int family=0,chunklog=3,scans=1;
    int pad=0;
    long long grades[5]{};
    // A selected half can reserve its final row for the identity of XOR.
    // The pair-loop lengths do not change. k denotes a zero row outside G.
    // The information weight of a surviving record is recovered exactly.
    template<int D> inline void joined(int addr,int i,int j){
        int z=ids[addr];if(!z)return;
        if(check){
            if(!(0<=(z&255)&&(z&255)<(z>>8)&&(z>>8)<L&&L<=j&&j<i&&i<k))throw logic_error("address");
            hash(trace,((U(i)<<32)|(U(j)<<16)|U(z))^U(bases));
        }
        int p0=rowid[z>>8],p1=rowid[z&255],p2=rowid[i],p3=rowid[j];
        const int d=4-int(p0==k)-int(p2==k);
        checks++;grades[d]++;
        int w=d;
        for(int b=0;b<D;b++)w+=pop(a[p0].w[b]^a[p1].w[b]^a[p2].w[b]^a[p3].w[b]);
        if(w<best||w<=tie_limit){
            int selected[4],h=0;
            if(p0!=k)selected[h++]=p0;
            selected[h++]=p1;
            if(p2!=k)selected[h++]=p2;
            selected[h++]=p3;
            if(h!=d)throw logic_error("wrong information weight");
            Bits z=a[p0];z.add(a[p1]);z.add(a[p2]);z.add(a[p3]);
            output(z,d,selected,w);
            // The whole query is charged. Every supported group divides 400000000.
            cout<<"F nav "<<bases<<" "<<checks<<" "<<i<<" "<<j<<" "<<((queries+bin(i-L)+j-L+1)<<way)<<char(10);
        }
    }
    alignas(64) uint32_t offsets[16]{};
    void patterns(){
        int h=width-chunklog;
        if(h<0||scans>(1<<h))throw logic_error("not enough addresses");
        vector<int> t(1<<h);
        iota(t.begin(),t.end(),0);
        if(family==1)stable_sort(t.begin(),t.end(),[](int a,int b){return __builtin_popcount(a)<__builtin_popcount(b);});
        if(family==2){
            // A linear subspace with the same number of slots but spaced-out generators.
            for(auto&u:t){
                int y=0,d=0;
                for(int s=0;s<h;s++)if((s&1)==0)y|=((u>>d++)&1)<<s;
                for(int s=1;s<h;s+=2)y|=((u>>d++)&1)<<s;
                u=y;
            }
        }
        for(int i=0;i<scans;i++)offsets[i]=uint32_t(t[i])<<chunklog;
    }
    template<int D,int K,int P>inline void stream(){
        static_assert(K*P<=64&&K*P>=8&&K>=4);
#if defined(__AVX512VPOPCNTDQ__) && !defined(SCALAR)
        const __m512i limit64=_mm512_set1_epi64(tau);
#endif
        unsigned center=~unsigned((family==0?K*P:K)-1);
        for(int i=L+1;i<k;i++){
            const U x=index[i],y=sig[i];
            for(int j=L;j<i;j++){
                const unsigned base=(x^index[j])&center;
                const U value=y^sig[j];
#if defined(__AVX512VPOPCNTDQ__) && !defined(SCALAR)
                __m512i rhs=_mm512_set1_epi64(value);
                U hits=0;
#pragma GCC unroll 16
                for(int b=0;b<K*P;b+=8){
                    unsigned start=base^offsets[b/K];
                    __m512i word;
                    if constexpr(K>=8)word=_mm512_load_si512(table+start+(b%K));
                    else{
                        __m256i a=_mm256_load_si256((const __m256i*)(table+start));
                        __m256i c=_mm256_load_si256((const __m256i*)(table+(base^offsets[b/K+1])));
                        word=_mm512_inserti64x4(_mm512_castsi256_si512(a),c,1);
                    }
                    __m512i pc=_mm512_popcnt_epi64(_mm512_xor_si512(rhs,word));
                    hits|=U(_mm512_cmp_epu64_mask(pc,limit64,_MM_CMPINT_LE))<<b;
                }
                while(hits){
                    int t=__builtin_ctzll(hits);hits&=hits-1;
                    joined<D>((base^offsets[t/K])+(t%K),i,j);
                }
#else
                for(int b=0;b<P;b++){
                    unsigned start=base^offsets[b];
                    for(int t=0;t<K;t++)if(__builtin_expect(pop(value^table[start+t])<=tau,0))
                        joined<D>(start+t,i,j);
                }
#endif
            }
        }
    }
    template<int D,int K,int P>void search(){
        while((elapsed()<end_time||bases<base_goal||quick<fast_goal||checks<full_goal)
                 &&bases<budget_bases&&best>1){
            advance_b<D>();prepare<K>();
            if(pad&1)index[L-1]=sig[L-1]=0;
            if(pad&2)index[k-1]=sig[k-1]=0;
            if(fifo)fill_list<K,false,true>();else fill_list<K,false,false>();
            if(check)for(int i=0;i<B;i++)valid+=bool(ids[i]);
            stream<D,K,P>();
            inserts+=bin(L);queries+=bin(k-L);quick+=1LL*K*P*bin(k-L);
        }
    }
    template<int D>void dispatch(){
        if(chunklog==way){
            if(way==3)search<D,8,1>();
            else if(way==4)search<D,16,1>();
            else if(way==5)search<D,32,1>();
            else if(way==6)search<D,64,1>();
            else throw logic_error("single group size");
        }
        else if(chunklog==2&&way==4)search<D,4,4>();
        else if(chunklog==2&&way==5)search<D,4,8>();
        else if(chunklog==2&&way==6)search<D,4,16>();
        else if(chunklog==3&&way==5)search<D,8,4>();
        else if(chunklog==3&&way==6)search<D,8,8>();
        else if(chunklog==4&&way==6)search<D,16,4>();
        else throw logic_error("width combination");
    }
    void start_search(string desc){
        replace(desc.begin(),desc.end(),'-',' ');
        istringstream opt(desc);string nm;
        opt>>nm>>pad>>family>>way>>chunklog>>tau>>fifo>>keep>>ratio>>split>>steps;
        if(!opt||nm!="b"||pad<0||pad>3||k<12||k>=N||r<80||r>=N||family<0||family>2||way<3||way>6||
           chunklog<2||chunklog>way||way-chunklog>4||tau<1||tau>32||
           (unsigned)fifo>1||(unsigned)keep>1||ratio<10||ratio>800||steps<1||steps>512||split<15||split>85)
            throw logic_error("bad search settings");
        sample=1;softbits=actual=64;
        width=clamp(int(round(log2(max(1,bin(min(256,k*split/100)))*ratio/100.))),6,16);
        choose(way);scans=1<<(way-chunklog);
        if(L<2||k-L<2)throw runtime_error("halves too small");
        a[k]=Bits{};
        if(pad&1)rowid[L-1]=k;
        if(pad&2)rowid[k-1]=k;
        patterns();singles_pairs();
        end_time=limit;
        if(getenv("FLOOR_WORK")&&budget_bases==numeric_limits<long long>::max()){
            const long long chunk=64LL*bin(k-k/2);
            fast_goal=400000000;
            base_goal=4*((fast_goal+chunk-1)/chunk);
            full_goal=checks+200000;limit+=100.;
        }
        restartEvery=2048;
        memset(table,0,sizeof(table));memset(ids,0,sizeof(ids));
        if(r<=128)dispatch<2>();else if(r<=256)dispatch<4>();else if(r<=512)dispatch<8>();else dispatch<16>();
        if((bases<base_goal||quick<fast_goal||checks<full_goal)&&best>1)
            throw logic_error("work incomplete");
        if(checks!=1LL*k*(k+1)/2+grades[2]+grades[3]+grades[4])throw logic_error("support counts");
        if((pad<3&&grades[2])||(!pad&&grades[3]))throw logic_error("unexpected grade");
        stats();
        cout<<"F grade "<<pad<<" "<<grades[2]<<" "<<grades[3]<<" "<<grades[4]<<char(10);
        cout<<"F goals "<<base_goal<<" "<<fast_goal<<" "<<full_goal<<" "<<end_time<<char(10);
        cout<<"F m "<<path<<" "<<trace<<" "<<valid<<" "<<tau<<" "<<B<<" "<<L<<" "<<actual<<char(10);
        cout<<"F addr "<<width-chunklog<<" "<<scans;
        for(int j=0;j<scans;j++)cout<<" "<<(offsets[j]>>chunklog);
        cout<<char(10);
    }
};
#ifndef BLEND_LIBRARY
int main(int argc,char**argv){
    try{
        if(argc<5)throw runtime_error("neigh H method seed seconds [origin] [rounds]");
        double start=argc>=6&&stod(argv[5])!=0?stod(argv[5]):now();cout<<setprecision(12);
        auto s=make_unique<Blend>(argv[1],stoull(argv[3]),start,stod(argv[4]));
        if(argc>=7&&stoll(argv[6]))s->budget_bases=stoll(argv[6]);
        if(string(argv[2]).substr(0,2)=="m-")s->go(argv[2]);else s->start_search(argv[2]);
    }catch(const exception&e){cerr<<e.what()<<endl;return 2;}return 0;
}
#endif



// ===== localbasis.hpp =====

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

namespace coverage {
// An information set is not assumed. Column order and rank of the supplied
// projection never enter the uniform-mask probability calculation.
struct Metrics{
    int rank=0,tail=0,checks=0,size=0;
    long long joined=0,pruned=0,examined=0,hits=0,queries=0;
    bool complete=true;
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
    double deadline=0.;
    explicit Uniform(int length,int dimension):n(length),r(dimension){
        if(n<1||n>N||r<0||r>n)throw logic_error("unsupported rank");
    }
    template<int D,class Report>
    inline void test(int w,int a,int b,int c,int d,int bound,Report&report){
        // The combination of pivot rows is an exact lift for a zero key.
        // Gray shifts through the kernel give all lifts without duplication.
        int v=lift[a],x=lift[b],y=lift[c],z=lift[d];
        Bits q;++m.joined;
        int outside=0;
        for(int i=0;i<D;i++){
            q.w[i]=rows[v].w[i]^rows[x].w[i]^rows[y].w[i]^rows[z].w[i];
            outside+=pop(q.w[i]&~occupied.w[i]);
        }
        if(outside>bound){++m.pruned;return;}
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
        links.clear();
        if(a==2){
            for(int i=0;i<l&&m.complete;i++){
                U u=key[i];++m.queries;
                for(int at=last[u&mask];at>=0&&m.complete;at=links[at].next){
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
                if(a<3)continue;
                for(int at=last[u&mask];at>=0&&m.complete;at=links[at].next){
                    auto &p=links[at];
                    if(p.key==u)test<D>(p.y==l?3:4,p.x,p.y,i,j,bound,report);
                    if(!(m.joined&8191)&&now()>=deadline){m.complete=false;return;}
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
        if(m.tail>tails||m.checks>63||now()>=deadline){
            m.complete=false;return m;
        }
        occupied=Bits{};
        for(int i=m.rank;i<r;i++)for(int u=0;u<(n+63)/64;u++){
            if(marked.w[u]&rows[i].w[u])throw logic_error("kernel error");
            occupied.w[u]|=rows[i].w[u];
        }
        rows.emplace_back(); // zero lift for dependent or padding label
        lift[j]=r;key[j]=0;
        int count=0;
        for(int i=0;i<m.size;i++){
            int x=lift[i];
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
}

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
        if(high>=32){collect(h,n,r,maxDegree,count,seed);return;}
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
    double expiry=1e90;
    int projection_passes=0,done=0,pre_rank=0,pre_count=0,final_rank=0;
    long long projected=0,hits0=0,examined0=0;
    void collect(const vector<Bits>&h,int n,int r,int maxDegree,int count,U seed){
        // Bounded discovery heuristic. A deadline or incomplete enumeration
        // is allowed here. No confidence statement is based on this route.
        int cfg=high-32,group=cfg/8,rule=cfg%8;
        int radius[]={2,3,3,4,4,4,4,4};
        int plus[]={7,14,19,17,20,23,26,30};
        if(group>5)throw logic_error("unsupported discovery policy");
        int pilot=group?min(count,(group>=3?12:4)):0;
        coverage::Filtration saved(n);
        if(pilot){
            int old=high;high=(group==2||group==4)?3:0;
            discover(h,n,r,maxDegree,pilot,seed);
            high=old;
            for(auto&v:row)saved.put(v,v.wt());
        }else for(auto&v:h){
            int w=v.wt();if(w&&w<=maxDegree)saved.put(v,w);
        }
        pre_rank=saved.count;pre_count=detected.size();final_rank=saved.count;
        if(pilot&&(saved.count==r||pre_count>2*r||(group==5&&saved.count==0)))return;
        auto basis=h;
        if(int(basis.size())!=r&&Reveal::eliminate(basis,n,nullptr)!=r)throw logic_error("row space changed");
        coverage::Uniform scan(n,r);
        mt19937_64 rnd(seed^81911357219ULL);
        int m=min(n,r+plus[rule]);
        auto put=[&](const Bits&x,int wt){saved.put(x,wt);};
        for(int it=pilot;it<count&&now()<expiry&&saved.count<r;it++){
            vector<int> p(n);iota(p.begin(),p.end(),0);
            for(int j=0;j<m;j++)swap(p[j],p[uniform_int_distribution<int>(j,n-1)(rnd)]);
            p.resize(m);
            auto info=scan.scan(basis,p,radius[rule],maxDegree,put,expiry,250000,18);
            projected+=info.joined;hits0+=info.hits;examined0+=info.examined;
            done+=info.complete;++projection_passes;++passes;
            if((projection_passes>=4&&!saved.count)||saved.dim(4)>=max(5,r/20))break;
        }
        row=saved.ordered();detected=row;seen=detected.size();final_rank=seen;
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



// ===== protect.hpp =====

// ===== companion.hpp =====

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

struct Walk:Scan{
    using Scan::Scan;
    template<int D>void run(int rounds,int changes,int width,U seed){
        if(!rounds||pr.rank<1||stopped())return;
        mt19937_64 rnd(seed);
        vector<int> columns=pr.outer;
        shuffle(columns.begin(),columns.end(),rnd);
        const int M=pr.rank,t=int(columns.size())-M,n=c.n;
        vector<Bits> z(c.k);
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
        vector<Bits> residue(M);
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
                if(w<best||debug)record(b,w,outside);
            }
        };
        alignas(64) U visible[N];
        for(int e=0;e<rounds&&!stopped();e++){
            if(e)for(int j=0;j<changes&&t;j++){
                for(int it=0;it<32;it++){
                    int i=rnd()%M,u=rnd()%t;
                    if(!residue[i].at(u))continue;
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
            comparisons+=M+bin(M);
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


namespace opposite {
// Preserve enough independent parity positions in the projection. A set of
// linearly independent columns of H can be erased with a unique lift, and
// the number of remaining parity checks is r minus the set size.
struct Protect{
    int view=0,mode=0,remaining=64,batches=4,steps=256,cut=16;
    double end=0;
    void read(string& desc){
        if(desc.rfind("e-",0)!=0)return;
        size_t pos=desc.find("-t-");if(pos==string::npos)throw logic_error("no base policy");
        string settings=desc.substr(2,pos-2);desc=desc.substr(pos+1);
        replace(settings.begin(),settings.end(),'-',' ');
        istringstream opt(settings);opt>>view>>mode>>remaining>>batches>>steps>>cut;
        if(!opt||view<0||view>4||mode<0||mode>3||remaining<1||remaining>256||
            batches<1||batches>80||steps<0||steps>65536||cut<2||cut>66)throw logic_error("bad local projection");
    }
    static vector<Bits> columns(Code& c){
        vector<Bits> g(c.n);
        for(int i=0;i<c.r;i++)g[c.p[i]].flip(i);
        for(int i=0;i<c.k;i++)g[c.f[i]]=c.a[i];
        return g;
    }
    static Bits erase_system(const vector<Bits>&g,vector<int> list,int rank,int goal,mt19937_64& rnd){
        RowSpan independent(rank);Bits set;
        if(!goal)return set;
        shuffle(list.begin(),list.end(),rnd);
        for(int i:list)if(independent.insert(g[i])){
            set.flip(i);
            if(!--goal)return set;
        }
        throw logic_error("insufficient erasure capacity");
    }
    // A few pivots within the subcode entirely contained in T.
    void inside(Projection& pr,Walk& scan,int rounds,U seed){
        const int d=int(pr.kernel.size());
        if(!d)return;
        auto rows=pr.kernel;
        auto piv=pr.freecols;auto rest=pr.pivots;
        mt19937_64 rnd(seed);
        for(int it=0;it<rounds&&!scan.stopped();it++){
            if(it&&rest.size())for(int rep=0;rep<6;rep++){
                int i=int(rnd()%d),j=int(rnd()%rest.size());
                if(!rows[i].at(rest[j]))continue;
                for(int l=0;l<d;l++)if(l!=i&&rows[l].at(rest[j]))rows[l].add(rows[i]);
                swap(piv[i],rest[j]);
            }
            for(int i=0;i<d;i++){
                scan.record(rows[i],rows[i].wt(),0);
                for(int j=0;j<i;j++){
                    Bits x=rows[i];x.add(rows[j]);scan.record(x,x.wt(),0);
                }
            }
        }
    }
    void before(Code& c,const Frozen& pick,U seed,bool check,double limit){
        if(!mode&&!view)return;
        end=min(limit*.70,c.elapsed()+max(.06,limit*.50));
        auto t=closure(c,pick.columns);
        if(t.wt()!=pick.closure)throw logic_error("mismatch of local closure");
        Projection pr(c,t);
        int b=pr.kernel.size(),h=c.r-pr.s;
        Walk scan(pr);scan.debug=check;scan.logging=true;scan.end=end;
        int radius=-1;
        if(mode){
            if(b<=17){
                radius=(mode>=2&&b<=8&&h>=32)?4:0;
                scan.exact(radius);
            }else if(mode==3)inside(pr,scan,256,seed^423515337ULL);
        }
        cout<<"F zone "<<pr.m<<" "<<pr.s<<" "<<b<<" "<<pr.rank<<" "<<h<<" "<<radius<<" "<<(radius>=0&&scan.complete)
            <<" "<<scan.examined<<" "<<scan.best<<" "<<c.best<<" "<<c.elapsed();
        for(int i=0;i<c.n;i++)if(t.at(i))cout<<" "<<i+1;
        cout<<char(10);
        if(!view||!steps)return;
        int want=min(pr.s,max(0,c.r-remaining));
        vector<int> all(c.n);iota(all.begin(),all.end(),0);
        auto g=columns(c);
        mt19937_64 rnd(seed^8191441976463ULL);
        int visits=0;long long work=0,hits=0,full=0;
        int best=N+1;
        for(int batch=0;batch<batches&&c.elapsed()<end;batch++){
            Bits fixed;
            if(view==3)fixed=t;
            else if(view!=4)fixed=erase_system(g,view==1?pr.inner:all,c.r,want,rnd);
            Projection clip(c,fixed);int r0=c.r-clip.s;
            if(view!=3&&(clip.kernel.size()||clip.rank!=c.k||clip.s!=(view==4?0:want)))throw logic_error("nonunique lift");
            if(view==1)for(int col:clip.inner)if(!t.at(col))throw logic_error("erased outside zone");
            Walk w(clip);w.debug=check;w.logging=true;w.end=end;
            U move=seed^842387425ULL^(U(batch+1)*0x9e3779b97f4a7c15ULL);
            w.run(steps,12,cut,move);
            visits+=w.passes;work+=w.comparisons;hits+=w.candidates;full+=w.full;best=min(best,w.best);
            cout<<"F clip "<<batch<<" "<<clip.m<<" "<<clip.s<<" "<<clip.rank<<" "<<r0<<" "<<w.passes<<" "<<w.best<<" "<<w.min_out;
            cout<<" "<<hex<<fixed.w[0];for(int j=1;64*j<c.n;j++)cout<<"."<<fixed.w[j];cout<<dec;
            cout<<char(10);
        }
        cout<<"F outer "<<visits<<" "<<work<<" "<<hits<<" "<<full<<" "<<best<<" "<<c.best<<" "<<c.elapsed()<<char(10);
    }
};
}



struct Locks:Blend{
    using Blend::Blend;
    int k0=0,r0=0,live=0,trial_k=0,trial_r=0,freecount=0,keepfixed=0;
    int style=0,cap=100,fraction=100,rounds=20,small=10;
    Relations rel;
    Frozen pick;
    mt19937_64 setup;
    long long changes=0,prep=0,restarts=0;
    int mover[N]{},sampling[N]{};
    double buildtime=0.;
    template<int D> inline void pivot(int i,int j){
        if(!a[i].at(j))throw logic_error("pivot");
        Bits v=a[i];v.flip(j);
        for(int e=0;e<k;e++){
            U m=U(0)-U(a[e].at(j));
            for(int t=0;t<D;t++)a[e].w[t]^=v.w[t]&m;
        }
        a[i]=v;a[i].flip(j);swap(f[i],p[j]);swaps++;
    }
    void synchronize(){
        if(k!=k0||r!=r0)throw logic_error("initial dimensions");
        if(!style){freecount=k;live=r;return;}
        vector<int> order(k);iota(order.begin(),order.end(),0);
        shuffle(order.begin(),order.end(),setup);
        int row[N],residual[N];bool chosen[N]{};
        fill(row,row+n,-1);fill(residual,residual+n,-1);
        for(int q=0;q<k;q++)row[f[q]]=q;
        for(int q=0;q<r;q++)residual[p[q]]=q;
        for(int x:pick.columns){
            int i=row[x];
            if(i<0){
                int j=residual[x];if(j<0)throw logic_error("absent coordinate");
                for(int l:order)if(!chosen[l]&&a[l].at(j)){i=l;break;}
                if(i<0)throw logic_error("dependent locked coordinates");
                row[f[i]]=-1;residual[f[i]]=j;row[x]=i;residual[x]=-1;
                pivot<8>(i,j);prep++;
            }
            if(chosen[i]||f[i]!=x)throw logic_error("bad locked column");
            chosen[i]=true;
        }
        // In the mobile rows, exactly the closure of the locked columns is zero.
        Bits nonzero;
        for(int i=0;i<k;i++)if(!chosen[i])for(int j=0;j<(r+63)/64;j++)nonzero.w[j]|=a[i].w[j];
        int q=0;for(int j=0;j<r;j++)if(nonzero.at(j)){
            if(q!=j){
                for(int i=0;i<k;i++)if(a[i].at(j)!=a[i].at(q)){a[i].flip(j);a[i].flip(q);}
                swap(p[j],p[q]);
            }
            q++;
        }
        if(q!=live)throw logic_error("closure disagreement");
        // Partial shortening drops a freshly sampled subset of the locked rows.
        int fixed=int(pick.columns.size());
        if(keepfixed<fixed){
            vector<int> pins;for(int i:order)if(chosen[i])pins.push_back(i);
            bool hide[N]{};for(int i=keepfixed;i<fixed;i++)hide[pins[i]]=true;
            int dest=0;
            for(int i=0;i<k;i++)if(!hide[i]){
                if(dest<i){
                    a[dest]=a[i];f[dest]=f[i];chosen[dest]=chosen[i];
                }
                dest++;
            }
            if(dest!=trial_k)throw logic_error("effective dimension");
        }
        k=trial_k;r=trial_r;
        q=0;for(int i=0;i<k;i++)if(!chosen[i])mover[q++]=i;
        if(q!=freecount)throw logic_error("mobile size");
        if(keepfixed){
            // Permute to avoid concentrating all selected locked rows in one list.
            int m[N]{};iota(m,m+k,0);
            for(int j=k-1;j>0;j--){
                int t=setup()%(j+1);swap(m[j],m[t]);swap(f[j],f[t]);swap(a[j],a[t]);
            }
            int inv[N];for(int j=0;j<k;j++)inv[m[j]]=j;
            for(int j=0;j<q;j++)mover[j]=inv[mover[j]];
        }
        iota(sampling,sampling+r,0);
        if(style==2){
            auto noise=setup;
            int perm[N];iota(perm,perm+r,0);
            for(int j=r-1;j>0;j--){
                int t=noise()%(j+1);
                for(int i=0;i<k;i++)if(a[i].at(t)!=a[i].at(j)){a[i].flip(t);a[i].flip(j);}
                swap(p[t],p[j]);swap(perm[t],perm[j]);
            }
            for(int j=0;j<r;j++)sampling[perm[j]]=j;
        }
        if(check){
            validate_basis();
            for(int t=0;t<r;t++){
                bool u=false;for(int i=0;i<freecount;i++)u|=a[mover[i]].at(sampling[t]);
                if(u!=(t<live))throw logic_error("active mask");
            }
        }
        a[k]=Bits{};restarts++;
    }
    template<int D>inline void advance_l(){
        if(!style){advance_b<D>();return;}
        if(bases&&bases%restartEvery==0){
            restart();synchronize();
        }else for(int it=0;it<steps&&live;it++)for(int u=0;u<32;u++){
            int i=mover[moves()%freecount],j=sampling[moves()%live];
            if(!a[i].at(j))continue;
            pivot<D>(i,j);changes++;break;
        }
        ++bases;
    }
    template<int D,int K,int P>void go(){
        const int sr=style==2||live<width+64?r:live;
        if(sr<width+64)throw logic_error("short signature");
        while((elapsed()<end_time||bases<base_goal||quick<fast_goal||checks<full_goal)
               &&bases<budget_bases&&best>1){
            advance_l<D>();
            int off=windows()%(sr-width-63);
            for(int i=0;i<k;i++){index[i]=a[i].slice(off)&mask;sig[i]=a[i].slice(off+width);}
            if(check){
                validate_basis();
                for(int i=0;i<k;i++){
                    hash(path,f[i]);for(int w=0;w<(r+63)/64;w++)hash(path,a[i].w[w]);
                }
                for(int j=0;j<r;j++)hash(path,p[j]);
            }
            if(pad&1)index[L-1]=sig[L-1]=0;
            if(pad&2)index[k-1]=sig[k-1]=0;
            fill_list<K,false,true>();
            if(check)for(int i=0;i<B;i++)valid+=bool(ids[i]);
            stream<D,K,P>();
            inserts+=bin(L);queries+=bin(k-L);quick+=1LL*K*P*bin(k-L);
        }
    }
    template<int D>void dispatch_l(){
        if(way==3&&chunklog==3)go<D,8,1>();
        else if(way==4&&chunklog==4)go<D,16,1>();
        else if(way==5&&chunklog==5)go<D,32,1>();
        else if(way==6&&chunklog==6)go<D,64,1>();
        else if(way==5&&chunklog==3)go<D,8,4>();
        else if(way==6&&chunklog==3)go<D,8,8>();
        else throw logic_error("group size");
    }
    void execute_l(string desc,U seed){
        opposite::Protect hedge;hedge.read(desc);
        replace(desc.begin(),desc.end(),'-',' ');
        istringstream opt(desc);string nm;
        opt>>nm>>style>>small>>rounds>>cap>>fraction>>pad>>family>>way>>chunklog>>tau>>fifo>>keep>>ratio>>split>>steps;
        if(!opt||nm!="t"||style<0||style>4||small<0||small>16||rounds<0||rounds>200||
           fraction<0||fraction>100||cap<1||cap>100||pad<0||pad>3||k<12||k>512||r<80||r>512||
           family<0||family>1||way<3||way>6||chunklog<3||chunklog>way||tau<1||tau>32||
           fifo!=1||(unsigned)keep>1||ratio<10||ratio>800||steps<1||steps>512||split<15||split>85)
            throw logic_error("invalid local settings");
        k0=k;r0=r;
        singles_pairs();
        end_time=limit;
        if(getenv("FLOOR_WORK")&&budget_bases==numeric_limits<long long>::max()){
            const long long chunk=64LL*bin(k0-k0/2);
            fast_goal=100000000;base_goal=4*((fast_goal+chunk-1)/chunk);
            full_goal=checks+25000;limit+=120.;
        }
        if(style){
            if(!rel.passes)rel.discover(h,n,r,small,rounds,seed^518218761ULL);
            pick.choose(*this,rel,(cap*k+50)/100,style,seed^89491221ULL,check);
            if(!pick.closure)style=0;
            else hedge.before(*this,pick,seed,check,end_time);
        }
        cout<<"F hedge "<<hedge.view<<" "<<hedge.mode<<" "<<hedge.remaining<<" "<<hedge.batches<<" "<<hedge.steps<<" "<<hedge.cut<<" "<<best<<" "<<elapsed()<<char(10);
        freecount=k-int(pick.columns.size());
        keepfixed=(fraction*int(pick.columns.size())+50)/100;
        live=n-pick.closure-freecount;
        if(live<0||freecount<12)throw logic_error("local rank");
        trial_k=freecount+keepfixed;trial_r=(!keepfixed&&live>=80)?live:r;
        setup.seed(seed^618791248384ULL);synchronize();
        sample=1;softbits=actual=64;
        width=clamp(int(round(log2(max(1,bin(min(256,k*split/100)))*ratio/100.))),6,16);
        choose(way);scans=1<<(way-chunklog);
        if(L<2||k-L<2)throw runtime_error("halves too small");
        a[k]=Bits{};
        if(pad&1)rowid[L-1]=k;
        if(pad&2)rowid[k-1]=k;
        patterns();restartEvery=2048;
        memset(table,0,sizeof(table));memset(ids,0,sizeof(ids));buildtime=elapsed();
        if(r<=128)dispatch_l<2>();else if(r<=256)dispatch_l<4>();else dispatch_l<8>();
        if((bases<base_goal||quick<fast_goal||checks<full_goal)&&best>1)
            throw logic_error("work incomplete");
        if(checks!=1LL*k0*(k0+1)/2+grades[2]+grades[3]+grades[4])throw logic_error("support counts");
        if(style&&changes+prep!=swaps)throw logic_error("move counts");
        stats();
        cout<<"F local "<<style<<" "<<small<<" "<<rounds<<" "<<cap<<" "<<fraction<<" "<<rel.passes
            <<" "<<rel.seen<<" "<<rel.row.size()<<" "<<pick.local<<" "<<pick.rank<<" "<<pick.closure<<" "<<pick.columns.size()
            <<" "<<freecount<<" "<<keepfixed<<" "<<live<<" "<<k<<" "<<r<<" "<<restarts<<" "<<prep<<" "<<changes<<" "<<buildtime<<char(10);
        cout<<"F grade "<<pad<<" "<<grades[2]<<" "<<grades[3]<<" "<<grades[4]<<char(10);
        cout<<"F goals "<<base_goal<<" "<<fast_goal<<" "<<full_goal<<" "<<end_time<<char(10);
        cout<<"F m "<<path<<" "<<trace<<" "<<valid<<" "<<tau<<" "<<B<<" "<<L<<" "<<actual<<char(10);
        cout<<"F addr "<<width-chunklog<<" "<<scans;
        for(int j=0;j<scans;j++)cout<<" "<<(offsets[j]>>chunklog);
        cout<<char(10);
    }
};
#ifndef LOCKS_LIBRARY
int main(int argc,char**argv){
    try{
        if(argc<5)throw runtime_error("locks H method seed seconds [origin] [rounds]");
        double t=argc>=6&&stod(argv[5])!=0?stod(argv[5]):now();cout<<setprecision(12);
        U seed=stoull(argv[3]);
        auto s=make_unique<Locks>(argv[1],seed,t,stod(argv[4]));
        if(argc>=7&&stoll(argv[6]))s->budget_bases=stoll(argv[6]);
        s->execute_l(argv[2],seed);
    }catch(const exception&e){cerr<<e.what()<<endl;return 2;}return 0;
}
#endif


struct Catalog: Locks{
    using Locks::Locks;
    struct Record{uint16_t i,j;};
    struct Spec{Record rec;int cost;};
    struct List{
        vector<Record> a;
        vector<int> price;
        int nfree=0,nfixed=0,target=0;
        long long low=0,sum=0,total=0;
    } left,right;
    mt19937_64 planrng;
    int group=0,rule=0,ration=0,front=0;
    long long joined_pairs=0,intersections=0;
    U pattern=52739561;
    Bits local_tail[N+1];
    inline int price(int i,int j)const{
        int d=1+(j!=k);
        for(int b=live>>6;b<(r+63)/64;b++)
            d+=pop(local_tail[i].w[b]^local_tail[j].w[b]);
        return d;
    }
    void assign(vector<int>&a0,vector<int>&b0,vector<int> current){
        if(!group){
            int d=(int(current.size())*split+50)/100;
            a0.assign(current.begin(),current.begin()+d);b0.assign(current.begin()+d,current.end());
            return;
        }
        // Rows with overlapping tails must stay on the same side to get
        // exact additive costs. The component sizes survive mobile pivots.
        int parent[N],owner[N];
        iota(parent,parent+k,0);fill(owner,owner+r,-1);
        auto root=[&](int i){while(i!=parent[i]){parent[i]=parent[parent[i]];i=parent[i];}return i;};
        for(int i:current){
            for(int j=live;j<r;j++)if(a[i].at(j)){
                if(owner[j]<0)owner[j]=i;
                else parent[root(i)]=root(owner[j]);
            }
        }
        vector<vector<int>> comps;
        fill(owner,owner+k,-1);
        for(int i:current){
            int&d=owner[root(i)];
            if(d<0){d=comps.size();comps.emplace_back();}
            comps[d].push_back(i);
        }
        stable_sort(comps.begin(),comps.end(),[](auto&x,auto&y){return x.size()>y.size();});
        for(auto&v:comps){
            int skew=(int(a0.size())+int(b0.size())+int(v.size()))*split;
            int extra=int(a0.size())*100-skew;
            bool go=abs(extra+100*int(v.size()))<=abs(extra);
            auto &dst=go?a0:b0;dst.insert(dst.end(),v.begin(),v.end());
        }
        if(check){
            for(int i:a0)for(int j:b0)
                for(int b=live>>6;b<(r+63)/64;b++)
                    if(local_tail[i].w[b]&local_tail[j].w[b])throw logic_error("interacting parts");
        }
    }
    void select(List&dst,vector<int> mobile,vector<int> pins,bool first){
        const int M=mobile.size(),J=pins.size();
        const int kept=(J*ration+50)/100;
        const int target=bin(M+kept+1);
        if(first&&target>=65536)throw logic_error("list too long");
        if(dst.target&&dst.target!=target)throw logic_error("unstable capacity");
        dst.nfree=M;dst.nfixed=J;dst.target=target;
        if(rule==4)stable_sort(pins.begin(),pins.end(),[&](int i,int j){return price(i,k)<price(j,k);});
        if(rule==0||rule==4)pins.resize(kept);
        mobile.insert(mobile.end(),pins.begin(),pins.end());
        const int len=mobile.size();
        vector<Spec> rows;rows.reserve(bin(len+1));
        for(int t=0;t<len;t++){
            int i=mobile[t];
            rows.push_back({{uint16_t(i),uint16_t(k)},price(i,k)});
            for(int l=0;l<t;l++){
                int j=mobile[l];
                rows.push_back({{uint16_t(i),uint16_t(j)},price(i,j)});
            }
        }
        shuffle(rows.begin(),rows.end(),planrng);
        if(rule==2)rows.resize(target);
        // Use bucket counts for stable ties. A random initial order rotates
        // equally costly records, independently of the exchange RNG.
        int index[N+2]{};
        if(rule!=3){
            for(auto&x:rows)index[x.cost+1]++;
            for(int i=1;i<=n+1;i++)index[i]+=index[i-1];
            vector<Spec> sorted(rows.size());
            for(auto&x:rows)sorted[index[x.cost]++]=x;
            rows.swap(sorted);
            if(rule==5)reverse(rows.begin(),rows.end());
        }
        if(int(rows.size())<target)throw logic_error("record count");
        rows.resize(target);
        dst.a.resize(target);dst.price.resize(target);
        for(int j=0;j<target;j++){
            auto &v=rows[j];int t=front&&first?target-1-j:j;
            dst.a[t]=v.rec;dst.price[t]=v.cost;
            dst.total++;dst.sum+=v.cost;dst.low+=v.cost<=2;
        }
    }
    void schedule(){
        vector<int> mobile,pins,x,y;
        bool freebit[N]{};
        for(int i=0;i<freecount;i++)freebit[mover[i]]=true;
        for(int i=0;i<k;i++){
            (freebit[i]?mobile:pins).push_back(i);
            local_tail[i]=a[i];
            for(int q=0;q<live/64;q++)local_tail[i].w[q]=0;
            if(live&63)local_tail[i].w[live/64]&=~U(0)<<(live&63);
            if(check&&freebit[i]&&local_tail[i].wt())throw logic_error("nonzero mobile tail");
        }
        shuffle(mobile.begin(),mobile.end(),planrng);
        shuffle(pins.begin(),pins.end(),planrng);
        assign(x,y,pins);
        int h=clamp(int(mobile.size())*split/100,2,int(mobile.size())-2);
        // Keep the RNG sequence identical irrespective of which records are retained.
        U saved=planrng();auto outside=planrng;
        planrng.seed(saved^49273011ULL);
        select(left,vector<int>(mobile.begin(),mobile.begin()+h),x,true);
        planrng.seed(saved^826227015ULL);
        select(right,vector<int>(mobile.begin()+h,mobile.end()),y,false);
        planrng=outside;
        memset(ids,0,sizeof(ids));
        if(check){
            int side[N+1]{};
            for(auto*l:{&left,&right}){
                int s=l==&left?1:2;
                for(int i=0;i<l->target;i++){
                    auto a=l->a[i];if(l->price[i]!=price(a.i,a.j))throw logic_error("price");
                    for(int j:{int(a.i),int(a.j)})if(j!=k){
                        if(side[j]&&side[j]!=s)throw logic_error("label reused");
                        side[j]=s;
                    }
                }
            }
        }
    }
    template<int D>inline void combine(int slot,int y){
        int id=ids[slot];if(!id)return;
        auto u=left.a[id-1],v=right.a[y];
        const int d=2+int(u.j!=k)+int(v.j!=k);
        int w=d;
        for(int b=0;b<D;b++)w+=pop(a[u.i].w[b]^a[u.j].w[b]^a[v.i].w[b]^a[v.j].w[b]);
        checks++;grades[d]++;
        if(check){
            int known=d;
            for(int b=live>>6;b<(r+63)/64;b++)
                known+=pop(local_tail[u.i].w[b]^local_tail[u.j].w[b]^local_tail[v.i].w[b]^local_tail[v.j].w[b]);
            if(known>w||known>left.price[id-1]+right.price[y])throw logic_error("cost triangle");
            if(known!=left.price[id-1]+right.price[y])intersections++;
            if(group&&known!=left.price[id-1]+right.price[y])throw logic_error("known cost");
            hash(trace,((U(y)<<16)|U(id))^U(bases));joined_pairs++;
        }
        if(w<best||w<=tie_limit){
            int selected[4],m=0;
            for(int q:{int(u.i),int(u.j),int(v.i),int(v.j)})if(q!=k)selected[m++]=q;
            Bits z=a[u.i];z.add(a[u.j]);z.add(a[v.i]);z.add(a[v.j]);
            if(m!=d)throw logic_error("information order");
            output(z,d,selected,w);
            cout<<"F nav "<<bases<<" "<<checks<<" "<<y<<" "<<id<<" "<<((queries+y+1)<<way)
                <<" "<<left.price[id-1]<<" "<<right.price[y]<<char(10);
        }
    }

    template<int D,int K,int P>void scan(){
        int sr=live<width+64?r:live;
        if(sr<width+64)throw logic_error("not enough bits");
        while((elapsed()<end_time||bases<base_goal||quick<fast_goal||checks<full_goal)
                 &&bases<budget_bases&&best>1){
            auto old=restarts;
            advance_l<D>();if(restarts!=old)schedule();
            int off=windows()%(sr-width-63);
            for(int i=0;i<k;i++){index[i]=a[i].slice(off)&mask;sig[i]=a[i].slice(off+width);}
            sig[k]=index[k]=0;
            if(check){
                validate_basis();
                for(int i=0;i<k;i++){
                    hash(path,f[i]);for(int w=0;w<(r+63)/64;w++)hash(path,a[i].w[w]);
                    for(int t=live;t<r;t++)if(a[i].at(t)!=local_tail[i].at(t))throw logic_error("tail changed");
                }
                for(int j=0;j<r;j++)hash(path,p[j]);
            }
            if(!keep)memset(ids,0,B*sizeof(uint16_t));
            memset(curs,0,(B/K)*sizeof(uint16_t));
            for(int t=0;t<left.target;t++){
                auto u=left.a[t];
                int x=(index[u.i]^index[u.j])/K;
                unsigned slot=x*K+(curs[x]++&(K-1));
                ids[slot]=t+1;
                table[slot]=sig[u.i]^sig[u.j];
            }
            if(check)for(int j=0;j<B;j++)valid+=bool(ids[j]);
#if defined(__AVX512VPOPCNTDQ__) && !defined(SCALAR)
            const __m512i limit64=_mm512_set1_epi64(tau);
#endif
            const unsigned center=~unsigned(K-1);
            for(int y=0;y<right.target;y++){
                const auto u=right.a[y];
                const unsigned base=(index[u.i]^index[u.j])&center;
                const U value=sig[u.i]^sig[u.j];
#if defined(__AVX512VPOPCNTDQ__) && !defined(SCALAR)
                __m512i rhs=_mm512_set1_epi64(value);
                U hits=0;
#pragma GCC unroll 16
                for(int b=0;b<K*P;b+=8){
                    unsigned start=base^offsets[b/K];
                    __m512i word=_mm512_load_si512(table+start+(b%K));
                    __m512i pc=_mm512_popcnt_epi64(_mm512_xor_si512(rhs,word));
                    hits|=U(_mm512_cmp_epu64_mask(pc,limit64,_MM_CMPINT_LE))<<b;
                }
                while(hits){
                    int t=__builtin_ctzll(hits);hits&=hits-1;
                    combine<D>((base^offsets[t/K])+(t%K),y);
                }
#else
                for(int b=0;b<P;b++){
                    unsigned start=base^offsets[b];
                    for(int t=0;t<K;t++)if(__builtin_expect(pop(value^table[start+t])<=tau,0))
                        combine<D>(start+t,y);
                }
#endif
            }
            inserts+=left.target;queries+=right.target;quick+=1LL*K*P*right.target;
        }
    }
    template<int D>void dispatch_c(){
        if(way==3&&chunklog==3)scan<D,8,1>();
        else if(way==4&&chunklog==4)scan<D,16,1>();
        else if(way==5&&chunklog==5)scan<D,32,1>();
        else if(way==6&&chunklog==6)scan<D,64,1>();
        else if(way==5&&chunklog==3)scan<D,8,4>();
        else if(way==6&&chunklog==3)scan<D,8,8>();
        else throw logic_error("group size");
    }
    void run_c(string desc,U seed,opposite::Protect* bumper=nullptr){
        replace(desc.begin(),desc.end(),'-',' ');
        istringstream opt(desc);string nm;
        opt>>nm>>group>>rule>>ration>>front>>pad>>family>>way>>chunklog>>tau>>fifo>>keep>>ratio>>split>>steps;
        if(!opt||nm!="c"||group<0||group>1||rule<0||rule>5||ration<0||ration>100||front<0||front>1||
                pad!=3||k<12||k>350||r<80||r>512||family<0||family>1||way<3||way>6||
                tau<1||tau>32||fifo!=1||(unsigned)keep>1||ratio<10||ratio>800||
                steps<1||steps>512||split<15||split>85||chunklog<3||chunklog>way)
            throw logic_error("invalid weighted record settings");
        k0=k;r0=r;
        singles_pairs();
        end_time=limit;
        if(getenv("FLOOR_WORK")&&budget_bases==numeric_limits<long long>::max()){
            const long long chunk=64LL*bin(k0-k0/2);
            fast_goal=100000000;base_goal=4*((fast_goal+chunk-1)/chunk);
            full_goal=checks+25000;limit+=120.;
        }
        style=1;small=10;rounds=20;
        if(!rel.passes)rel.discover(h,n,r,small,rounds,seed^518218761ULL);
        pick.choose(*this,rel,k,style,seed^89491221ULL,check);
        if(bumper&&pick.closure)bumper->before(*this,pick,seed,check,end_time);
        freecount=k-int(pick.columns.size());keepfixed=k-freecount;live=n-pick.closure-freecount;
        if(live<0||freecount<12)throw logic_error("local rank");
        trial_k=k;trial_r=r;
        setup.seed(seed^618791248384ULL);planrng.seed(seed^52715494ULL);
        synchronize();schedule();
        sample=1;softbits=actual=64;
        width=clamp(int(round(log2(max(1,left.target)*ratio/100.))),6,16);
        choose(way);scans=1<<(way-chunklog);
        patterns();restartEvery=2048;
        memset(table,0,sizeof(table));memset(ids,0,sizeof(ids));buildtime=elapsed();
        if(r<=128)dispatch_c<2>();else if(r<=256)dispatch_c<4>();else dispatch_c<8>();
        if((bases<base_goal||quick<fast_goal||checks<full_goal)&&best>1)throw logic_error("work incomplete");
        if(checks!=1LL*k0*(k0+1)/2+grades[2]+grades[3]+grades[4])throw logic_error("support counts");
        if(changes+prep!=swaps)throw logic_error("move counts");
        stats();
        cout<<"F plan "<<group<<" "<<rule<<" "<<ration<<" "<<front<<" "<<rel.passes<<" "<<rel.seen<<" "<<rel.row.size()
            <<" "<<pick.local<<" "<<pick.rank<<" "<<pick.closure<<" "<<keepfixed<<" "<<freecount<<" "<<live
            <<" "<<restarts<<" "<<prep<<" "<<changes<<" "<<buildtime<<char(10);
        for(List*q:{&left,&right})cout<<"F "<<(q==&left?"left":"right")<<" "<<q->nfree<<" "<<q->nfixed<<" "<<q->target
            <<" "<<q->low<<" "<<q->total<<" "<<q->sum<<char(10);
        cout<<"F grade "<<pad<<" "<<grades[2]<<" "<<grades[3]<<" "<<grades[4]<<char(10);
        cout<<"F goals "<<base_goal<<" "<<fast_goal<<" "<<full_goal<<" "<<end_time<<char(10);
        cout<<"F m "<<path<<" "<<trace<<" "<<valid<<" "<<tau<<" "<<B<<" "<<left.target<<" "<<actual<<char(10);
        cout<<"F addr "<<width-chunklog<<" "<<scans;
        for(int j=0;j<scans;j++)cout<<" "<<(offsets[j]>>chunklog);
        cout<<char(10);
    }
};
#ifndef COSTRECORDS_LIBRARY
int main(int argc,char**argv){
    try{
        if(argc<5)throw runtime_error("costrecords H method seed seconds [origin] [rounds]");
        double t=argc>=6&&stod(argv[5])!=0?stod(argv[5]):now();cout<<setprecision(12);
        U seed=stoull(argv[3]);
        auto s=make_unique<Catalog>(argv[1],seed,t,stod(argv[4]));
        if(argc>=7&&stoll(argv[6]))s->budget_bases=stoll(argv[6]);
        s->run_c(argv[2],seed);
    }catch(const exception&e){cerr<<e.what()<<endl;return 2;}return 0;
}
#endif


// ===== tiles.cpp =====
// Joint minimization over a subspace of omitted information rows.
// The soft indices are partitioned by the omitted rows' incidence patterns.
#define MIRROR_LIBRARY

// ===== mirror.cpp =====
// Compare a codeword and its translates by one or both omitted unit messages.
// A unit message is chosen first. Its residual specifies disjoint hard and soft
// positions, so one signature distance gives both tests for a fresh record.
#define BLEND_LIBRARY

#if defined(__BMI2__)
#include <immintrin.h>
#endif
struct Mirror: Blend{
    using Blend::Blend;
    int dims=0,use=0,margin=0,minimum=0;
    int anti=0,scorebits=0,low=0,high=0,cut[65]{},red[65]{};
    long long tiers[3]{},covered=0,hit[4]{},hist[7]{},highcalls=0;
    struct Collect{
        int pos[8]{},shift[8]{};U mask[8]{};int count=0,take=0;
        void feed(int i,U v,int limit){
            if(!v||take>=limit)return;
            pos[count]=i;mask[count]=v;shift[count++]=take;
            take+=pop(v);
        }
        static inline U extract(U x,U m){
#if defined(__BMI2__)
            return _pext_u64(x,m);
#else
            U a=0;
            for(U bit=1;m;m&=m-1,bit<<=1)if(x&(m&-m))a|=bit;
            return a;
#endif
        }
        inline U read(const Bits&x)const{
            U v=0;
            for(int j=0;j<count;j++)v|=extract(x.w[pos[j]],mask[j])<<shift[j];
            return v;
        }
    };
    void observe(){
        const int M=(r+63)/64;int start=windows()%M,side=k-1;
        Collect on,off,both,neither;
        for(int j=0;j<M;j++){
            int u=(start+j)%M;U valid=~U(0);if(u==M-1&&(r&63))valid>>=64-(r&63);
            U z=a[side].w[u];
            on.feed(u,z,64);off.feed(u,~z&valid,width);
            if(dims>1){
                U x=a[L-1].w[u];
                both.feed(u,z&x,64);neither.feed(u,~(z|x)&valid,width);
            }
        }
        if(dims>1&&both.take>=minimum&&neither.take>=width){anti=2;on=both;off=neither;}
        else if(on.take>=32&&off.take>=width)anti=1;
        else anti=0;
        if(!anti){
            int off=int(start)%(r-63-width);
            for(int i=0;i<k;i++){index[i]=a[i].slice(off)&mask;sig[i]=a[i].slice(off+width);}
            scorebits=64;
        }else{
            scorebits=min(64,on.take);
            for(int i=0;i<k;i++){index[i]=off.read(a[i])&mask;sig[i]=on.read(a[i]);}
            if(check){
                for(int q=0;q<anti;q++){
                    int i=q?L-1:k-1;
                    if(index[i]||pop(sig[i])!=scorebits)throw logic_error("inconsistent translation");
                }
            }
        }
        low=cut[scorebits];high=scorebits-red[scorebits];
        if(low>=high)throw logic_error("overlapping tails");
        if(check){
            validate_basis();
            for(int i=0;i<k;i++){
                hash(path,f[i]);for(int w=0;w<(r+63)/64;w++)hash(path,a[i].w[w]);
            }
            for(int j=0;j<r;j++)hash(path,p[j]);
        }
    }
    template<int D>inline void evaluate(int id,int i,int j,int ab,int h){
        int p0=rowid[id>>8],p1=rowid[id&255],p2=rowid[i],p3=rowid[j];
        int A=(ab&1)?k-1:k,B=(ab&2)?L-1:k;
        const int d=4-int(p0==k)-int(p2==k)+__builtin_popcount(ab);
        checks++;hist[d]++;hit[ab]++;highcalls+=h;
        if(check){
            if(!(0<=(id&255)&&(id&255)<(id>>8)&&(id>>8)<L&&L<=j&&j<i&&i<k))throw logic_error("record");
            hash(trace,((U(i)<<32)|(U(j)<<16)|U(id))^U(bases)^(U(ab)<<58));
        }
        int w=d;
        for(int t=0;t<D;t++){
            U v=a[p0].w[t]^a[p1].w[t]^a[p2].w[t]^a[p3].w[t];
            w+=pop(v^a[A].w[t]^a[B].w[t]);
        }
        if(w<best||w<=tie_limit){
            int selected[6],c=0;
            for(int pos:{p0,p1,p2,p3,A,B})if(pos!=k)selected[c++]=pos;
            if(c!=d)throw logic_error("information weight");
            Bits z;for(int u=0;u<c;u++)z.add(a[selected[u]]);
            output(z,d,selected,w);
            cout<<"F nav "<<bases<<" "<<checks<<" "<<i<<" "<<j<<" "<<((queries+bin(i-L)+j-L+1)<<way)
                <<" "<<ab<<" "<<anti<<char(10);
        }
    }
    template<int D,bool T>inline void handle(int slot,int i,int j,U value){
        int id=ids[slot];if(!id)return;
        if(T&&pop(table[slot]^value)>low){
            evaluate<D>(id,i,j,1,1);
            if(anti==2&&use>=2)evaluate<D>(id,i,j,2,1);
        }else{
            evaluate<D>(id,i,j,0,0);
            if(T&&anti==2&&use>=3)evaluate<D>(id,i,j,3,0);
        }
    }
    template<int D,int K,int P,bool T>inline void apply_tail(){
#if defined(__AVX512VPOPCNTDQ__) && !defined(SCALAR)
        const __m512i l=_mm512_set1_epi64(low);
        const __m512i delta=_mm512_set1_epi64(-(low+1));
        const __m512i mid=_mm512_set1_epi64(high-low-1);
#endif
        unsigned center=~unsigned(K-1);
        for(int i=L+1;i<k;i++){
            const U x=index[i],y=sig[i];
            for(int j=L;j<i;j++){
                const unsigned base=(x^index[j])&center;
                const U value=y^sig[j];
#if defined(__AVX512VPOPCNTDQ__) && !defined(SCALAR)
                __m512i rhs=_mm512_set1_epi64(value);
                U hits=0;
#pragma GCC unroll 16
                for(int b=0;b<K*P;b+=8){
                    unsigned start=base^offsets[b/K];
                    __m512i word=_mm512_load_si512(table+start+(b%K));
                    __m512i pc=_mm512_popcnt_epi64(_mm512_xor_si512(rhs,word));
                    if constexpr(T)
                        hits|=U(_mm512_cmp_epu64_mask(_mm512_add_epi64(pc,delta),mid,_MM_CMPINT_GE))<<b;
                    else hits|=U(_mm512_cmp_epu64_mask(pc,l,_MM_CMPINT_LE))<<b;
                }
                while(hits){
                    int t=__builtin_ctzll(hits);hits&=hits-1;
                    handle<D,T>((base^offsets[t/K])+(t%K),i,j,value);
                }
#else
                for(int b=0;b<P;b++){
                    unsigned start=base^offsets[b];
                    for(int t=0;t<K;t++){
                        int d=pop(value^table[start+t]);
                        if(__builtin_expect(d<=low||(T&&d>=high),0))
                            handle<D,T>(start+t,i,j,value);
                    }
                }
#endif
            }
        }
    }
    template<int D,int K,int P>void series(){
        while((elapsed()<end_time||bases<base_goal||quick<fast_goal||checks<full_goal)
                 &&bases<budget_bases&&best>1){
            advance_b<D>();
            if(!dims){prepare<K>();scorebits=64;low=tau;high=65;anti=0;}
            else observe();
            covered+=scorebits;tiers[anti]++;
            index[L-1]=sig[L-1]=index[k-1]=sig[k-1]=0;
            fill_list<K,false,true>();
            if(check)for(int i=0;i<B;i++)valid+=bool(ids[i]);
            if(anti&&use)apply_tail<D,K,P,true>();else apply_tail<D,K,P,false>();
            inserts+=bin(L);queries+=bin(k-L);quick+=1LL*K*P*bin(k-L);
        }
    }
    template<int D>void dispatch_m(){
        if(chunklog==way){
            if(way==3)series<D,8,1>();else if(way==4)series<D,16,1>();
            else if(way==5)series<D,32,1>();else if(way==6)series<D,64,1>();
            else throw logic_error("group size");
        }else if(chunklog==3&&way==5)series<D,8,4>();
        else if(chunklog==3&&way==6)series<D,8,8>();
        else throw logic_error("probe layout");
    }
    void run_m(string desc){
        replace(desc.begin(),desc.end(),'-',' ');
        istringstream opt(desc);string nm;
        opt>>nm>>dims>>use>>margin>>minimum>>pad>>family>>way>>chunklog>>tau>>fifo>>keep>>ratio>>split>>steps;
        if(!opt||nm!="y"||dims<0||dims>2||use<0||use>3||margin<0||margin>8||minimum<32||minimum>64||
           pad!=3||k<12||k>512||r<80||r>512||family<0||family>1||way<3||way>6||
           chunklog<3||chunklog>way||(chunklog!=way&&family!=1)||tau<13||tau>25||fifo!=1||
           (unsigned)keep>1||ratio<10||ratio>800||steps<1||steps>512||split<15||split>85)
            throw logic_error("bad mirror settings");
        sample=1;softbits=actual=64;
        width=clamp(int(round(log2(max(1,bin(min(256,k*split/100)))*ratio/100.))),6,16);
        choose(way);scans=1<<(way-chunklog);
        if(L<2||k-L<2)throw runtime_error("halves too small");
        a[k]=Bits{};rowid[L-1]=rowid[k-1]=k;
        patterns();singles_pairs();
        for(int p=32;p<=64;p++){
            cut[p]=max(0,int(round((p-1)*.5+(tau-31.5)*sqrt(p/64.))));
            red[p]=max(0,cut[p]-margin);
        }
        end_time=limit;
        if(getenv("FLOOR_WORK")&&budget_bases==numeric_limits<long long>::max()){
            const long long chunk=64LL*bin(k-k/2);
            fast_goal=400000000;
            base_goal=4*((fast_goal+chunk-1)/chunk);
            full_goal=checks+200000;limit+=100.;
        }
        restartEvery=2048;
        memset(table,0,sizeof(table));memset(ids,0,sizeof(ids));
        if(r<=128)dispatch_m<2>();else if(r<=256)dispatch_m<4>();else dispatch_m<8>();
        if((bases<base_goal||quick<fast_goal||checks<full_goal)&&best>1)throw logic_error("work incomplete");
        if(checks!=1LL*k*(k+1)/2+hist[2]+hist[3]+hist[4]+hist[5]+hist[6])throw logic_error("grade counts");
        if(highcalls!=hit[1]+hit[2]||hit[3]>hit[0]||hit[2]>hit[1])throw logic_error("tail counts");
        stats();
        cout<<"F tails "<<dims<<" "<<use<<" "<<margin<<" "<<minimum<<" "<<covered<<" "<<tiers[0]<<" "<<tiers[1]<<" "<<tiers[2]
            <<" "<<hit[0]<<" "<<hit[1]<<" "<<hit[2]<<" "<<hit[3]<<char(10);
        cout<<"F grade "<<pad<<" "<<hist[2]<<" "<<hist[3]<<" "<<hist[4]<<" "<<hist[5]<<" "<<hist[6]<<char(10);
        cout<<"F goals "<<base_goal<<" "<<fast_goal<<" "<<full_goal<<" "<<end_time<<char(10);
        cout<<"F m "<<path<<" "<<trace<<" "<<valid<<" "<<tau<<" "<<B<<" "<<L<<" "<<actual<<char(10);
        cout<<"F addr "<<width-chunklog<<" "<<scans;
        for(int j=0;j<scans;j++)cout<<" "<<(offsets[j]>>chunklog);
        cout<<char(10);
    }
};
#ifndef MIRROR_LIBRARY
int main(int argc,char**argv){
    try{
        if(argc<5)throw runtime_error("mirror H method seed seconds [origin] [rounds]");
        double start=argc>=6&&stod(argv[5])!=0?stod(argv[5]):now();cout<<setprecision(12);
        auto s=make_unique<Mirror>(argv[1],stoull(argv[3]),start,stod(argv[4]));
        if(argc>=7&&stoll(argv[6]))s->budget_bases=stoll(argv[6]);
        s->run_m(argv[2]);
    }catch(const exception&e){cerr<<e.what()<<endl;return 2;}return 0;
}
#endif


struct Tiles:Mirror{
    using Mirror::Mirror;
    int first=0,second=0,freeRow[4]{},q=0,fold=0,bits=0,len[4]{},center[4]{},tot=0;
    U packedCenter=0,blockMask[4]{};
    Bits translation[16];
    long long sizes[5]{},grade[9]{},switched[5]{},missing=0;
    inline static U ones(int x){return x>=64?~U(0):(U(1)<<x)-1;}
    template<int D,int J>bool gather(int active,int start){
        constexpr int S=64/J;
        Collect pos[5];
        int hard=width-chunklog;
        int n=(r+63)/64;int zeroSlots=S*(J-active);
        for(int j=0;j<n;j++){
            int u=(start+j)%n;
            U valid=ones(r-64*u);
            U z=valid,unit[4]{};
            for(int t=0;t<active;t++){
                U c=a[freeRow[t]].w[u];
                for(int l=0;l<t;l++)unit[l]&=~c;
                unit[t]=z&c;z&=~c;
            }
            pos[4].feed(u,z,hard+zeroSlots);
            for(int t=0;t<active;t++)pos[t].feed(u,unit[t],S);
        }
        if(pos[4].take<hard)return false;
        int rem=pos[4].take-hard;
        bits=0;
        for(int t=0;t<J;t++){
            if(t<active){
                int b=min(S,pos[t].take);
                if((b+margin)&1)--b;
                if(b<6)return false;
                len[t]=b;
            }else{
                len[t]=min(S,rem);rem-=len[t];
            }
            bits+=len[t];
        }
        if(bits<minimum)return false;
        U ctl=ones(bits);
        if constexpr(J>1){
            ctl=0;
            for(int i=active;i<J;i++)ctl|=ones(len[i])<<((i-active)*S);
        }
        for(int i=0;i<k;i++){
            U v=pos[4].read(a[i]);
            index[i]=(v&ones(hard))<<chunklog;
            U y=0;
            if constexpr(J>1){
                if(active<J)y=((v>>hard)&ctl)<<(S*active);
            }
            for(int t=0;t<active;t++)y|=(pos[t].read(a[i])&ones(len[t]))<<(S*t);
            sig[i]=y;
        }
        if(check){
            for(int i=0;i<active;i++)if(index[freeRow[i]]||sig[freeRow[i]]!=(ones(len[i])<<(S*i)))
                throw logic_error("inconsistent group");
        }
        q=active;return true;
    }
    template<int D,int J>void observe_sections(){
        constexpr int S=64/J;
        U coin=windows();q=0;
        for(int t=dims;t>=1;t--)if(gather<D,J>(t,coin%((r+63)/64)))break;
        if(!q){
            int off=coin%(r-width-63);
            for(int i=0;i<k;i++){index[i]=a[i].slice(off)&mask;sig[i]=a[i].slice(off+width);}
            bits=64;
            for(int i=0;i<J;i++)len[i]=S;
        }
        fold=(use==0||use==4)?0:q;
        for(int b=1;b<(1<<fold);b++){
            const int z=__builtin_ctz(b);
            for(int j=0;j<D;j++)translation[b].w[j]=translation[b&(b-1)].w[j]^a[freeRow[z]].w[j];
        }
        tot=0;packedCenter=0;low=cut[bits];
        for(int t=0;t<J;t++){
            center[t]=(t<fold?(len[t]+margin)/2:len[t]);
            tot+=center[t];packedCenter|=U(center[t])<<(S*t);
            blockMask[t]=ones(len[t])<<(S*t);
        }
        if(tot<low)throw logic_error("invalid threshold");
        if(check){
            validate_basis();
            for(int i=0;i<k;i++){
                hash(path,f[i]);for(int w=0;w<(r+63)/64;w++)hash(path,a[i].w[w]);
            }
            for(int j=0;j<r;j++)hash(path,p[j]);
            for(int i=0;i<k;i++){hash(signature_path,index[i]);hash(signature_path,sig[i]);}
        }
        sizes[q]++;covered+=bits;
        sig[L-1]=index[L-1]=sig[k-1]=index[k-1]=0;
    }
    U signature_path=83359813;
    template<int D>inline void visit(int id,int i,int j,int ab){
        const int p0=rowid[id>>8],p1=rowid[id&255],p2=rowid[i],p3=rowid[j];
        const int cnt=4-int(p0==k)-int(p2==k),d=cnt+pop(ab);
        grade[d]++;switched[d-cnt]++;checks++;
        if(check){
            if(!(first<=(id&255)&&(id&255)<(id>>8)&&(id>>8)<L&&second<=j&&j<i&&i<k&&ab<(1<<fold)))
                throw logic_error("record");
            hash(trace,((U(i)<<32)|(U(j)<<16)|U(id))^U(bases)^(U(ab)<<58));
        }
        int w=d;
        for(int t=0;t<D;t++)w+=pop(a[p0].w[t]^a[p1].w[t]^a[p2].w[t]^a[p3].w[t]^translation[ab].w[t]);
        if(w<best||w<=tie_limit){
            int P[8],u=0;
            for(int v:{p0,p1,p2,p3})if(v!=k)P[u++]=v;
            for(unsigned x=ab;x;x&=x-1)P[u++]=freeRow[__builtin_ctz(x)];
            if(u!=d)throw logic_error("order");
            Bits z;for(int l=0;l<d;l++)z.add(a[P[l]]);
            output(z,d,P,w);
            if(w==best)cout<<"F nav "<<bases<<" "<<checks<<" "<<i<<" "<<j<<" "<<((queries+bin(i-second)+j-second+1)<<way)
                <<" "<<ab<<" "<<fold<<char(10);
        }
    }
    template<int J>inline int derive(U x)const{
        int ab=0;
        for(int t=0;t<fold;t++)if(pop(x&blockMask[t])>center[t])ab|=1<<t;
        return ab;
    }
    template<int J>inline int cost(U x)const{
        constexpr int S=64/J;
        int z=tot;
        for(int i=0;i<J;i++)z-=abs(center[i]-pop((x>>(S*i))&ones(S)));
        return z;
    }
    template<int D,int J>inline void respond(int slot,int i,int j,U value){
        int id=ids[slot];if(!id)return;
        U d=table[slot]^value;
        int ab=derive<J>(d);
        if(check){
            if(cost<J>(d)>low)throw logic_error("incorrect threshold");
            U z=d;
            for(int b=0;b<fold;b++)if((ab>>b)&1)z^=blockMask[b];
            if(pop(z)+margin*pop(ab)!=cost<J>(d))throw logic_error("nonminimal");
        }
        visit<D>(id,i,j,ab);
        if(use==2){
            for(int b=0;b<(1<<fold);b++)if(b!=ab){
                U z=d;for(int l=0;l<fold;l++)if((b>>l)&1)z^=blockMask[l];
                if(pop(z)+margin*pop(b)<=low)visit<D>(id,i,j,b);
            }
        }
    }
    template<int D,int J,int K,int P>inline void pass(){
#if defined(__AVX512VPOPCNTDQ__) && defined(__AVX512BITALG__) && !defined(SCALAR)
        const __m512i mid=_mm512_set1_epi64(packedCenter),test=_mm512_set1_epi64(tot-low);
#endif
        const unsigned fixed=~unsigned(K-1);
        for(int i=second+1;i<k;i++){
            const U x=index[i],y=sig[i];
            for(int j=second;j<i;j++){
                unsigned base=(x^index[j])&fixed;
                U value=y^sig[j];
#if defined(__AVX512VPOPCNTDQ__) && defined(__AVX512BITALG__) && !defined(SCALAR)
                __m512i rhs=_mm512_set1_epi64(value);
                U hits=0;
#pragma GCC unroll 16
                for(int b=0;b<K*P;b+=8){
                    unsigned start=base^offsets[b/K];
                    __m512i z=_mm512_xor_si512(rhs,_mm512_load_si512(table+start+(b%K)));
                    if constexpr(J==1)z=_mm512_popcnt_epi64(z);
                    else if constexpr(J==2)z=_mm512_popcnt_epi32(z);
                    else z=_mm512_popcnt_epi16(z);
                    __m512i score=_mm512_sad_epu8(z,mid);
                    hits|=U(_mm512_cmp_epu64_mask(score,test,_MM_CMPINT_GE))<<b;
                }
                while(hits){
                    int t=__builtin_ctzll(hits);hits&=hits-1;
                    respond<D,J>((base^offsets[t/K])+(t%K),i,j,value);
                }
#else
                for(int b=0;b<P;b++){
                    unsigned start=base^offsets[b];
                    for(int t=0;t<K;t++)if(__builtin_expect(cost<J>(value^table[start+t])<=low,0))
                        respond<D,J>(start+t,i,j,value);
                }
#endif
            }
        }
    }
    // A matched audit evaluates exactly one full word per query.
    // The rank test is shared and the fallback is the first legal pair.
    template<int D,int J>void top(){
        int K=1<<chunklog;
        for(int i=second+1;i<k;i++)for(int j=second;j<i;j++){
            unsigned base=(index[i]^index[j])&~unsigned(K-1);
            U value=sig[i]^sig[j];
            int bestcost=999,slot=-1;
            for(int b=0;b<scans;b++){
                int start=base^offsets[b];
                for(int t=0;t<K;t++){
                    int d=cost<J>(value^table[start+t]);
                    if(d<bestcost&&ids[start+t]){slot=start+t;bestcost=d;}
                }
            }
            if(slot<0){missing++;visit<D>(((first+1)<<8)|first,i,j,0);}
            else visit<D>(ids[slot],i,j,derive<J>(value^table[slot]));
        }
    }
    template<int D,int J,int K,int P>void loop(){
        while((elapsed()<end_time||bases<base_goal||quick<fast_goal||checks<full_goal)
                &&bases<budget_bases&&best>1){
            advance_b<D>();observe_sections<D,J>();
            memset(ids,0,B*sizeof(uint16_t));memset(curs,0,(B/K)*sizeof(uint16_t));
            for(int i=first+1;i<L;i++)for(int j=first;j<i;j++){
                unsigned a0=(index[i]^index[j])/K,slot=a0*K+(curs[a0]++&(K-1));
                table[slot]=sig[i]^sig[j];ids[slot]=(i<<8)|j;
            }
            if(check)for(int j=0;j<B;j++)valid+=bool(ids[j]);
            if(use==3||use==4)top<D,J>();else pass<D,J,K,P>();
            inserts+=bin(L-first);queries+=bin(k-second);quick+=1LL*K*P*bin(k-second);
        }
    }
    template<int D,int J>void kernel(){
        if(chunklog==way){
            if(way==3)loop<D,J,8,1>();else if(way==4)loop<D,J,16,1>();
            else if(way==5)loop<D,J,32,1>();else if(way==6)loop<D,J,64,1>();
            else throw logic_error("layout");
        }else if(chunklog==3&&way==5)loop<D,J,8,4>();
        else if(chunklog==3&&way==6)loop<D,J,8,8>();
        else throw logic_error("schedule");
    }
    template<int D>void dispatch_t(){
        if(dims<=1)kernel<D,1>();else if(dims==2)kernel<D,2>();else kernel<D,4>();
    }
    void run_t(string desc){
        replace(desc.begin(),desc.end(),'-',' ');
        istringstream opt(desc);string nm;
        opt>>nm>>dims>>use>>margin>>minimum>>pad>>family>>way>>chunklog>>tau>>fifo>>keep>>ratio>>split>>steps;
        if(!opt||nm!="j"||dims<0||dims>4||use<0||use>4||margin<0||margin>6||minimum<32||minimum>64||
           pad!=3||k<12||k>512||r<80||r>512||family<0||family>1||way<3||way>6||
           chunklog<3||chunklog>way||(chunklog!=way&&family!=1)||tau<13||tau>25||fifo!=1||
           keep||ratio<10||ratio>800||steps<1||steps>512||split<15||split>85)
            throw logic_error("bad subspace settings");
        sample=1;softbits=actual=64;
        width=clamp(int(round(log2(max(1,bin(min(256,k*split/100)))*ratio/100.))),6,16);
        choose(way);scans=1<<(way-chunklog);
        if(L<4||k-L<4)throw runtime_error("halves too small");
        first=dims>=4;second=L+(dims>=3);
        freeRow[0]=k-1;freeRow[1]=L-1;freeRow[2]=L;freeRow[3]=0;
        a[k]=Bits{};rowid[L-1]=rowid[k-1]=k;
        patterns();singles_pairs();
        for(int p=32;p<=64;p++)cut[p]=max(0,int(round((p-1)*.5+(tau-31.5)*sqrt(p/64.))));
        end_time=limit;
        if(getenv("FLOOR_WORK")&&budget_bases==numeric_limits<long long>::max()){
            const long long chunk=64LL*bin(k-k/2);
            fast_goal=200000000;
            base_goal=4*((fast_goal+chunk-1)/chunk);
            full_goal=checks+80000;limit+=120.;
            if(use>=3){base_goal=256;full_goal=checks;fast_goal=0;}
        }
        restartEvery=2048;
        memset(table,0,sizeof(table));memset(ids,0,sizeof(ids));
        if(r<=128)dispatch_t<2>();else if(r<=256)dispatch_t<4>();else dispatch_t<8>();
        if((bases<base_goal||quick<fast_goal||checks<full_goal)&&best>1)throw logic_error("work incomplete");
        if(checks!=1LL*k*(k+1)/2+accumulate(grade,grade+9,0LL)||checks!=1LL*k*(k+1)/2+accumulate(switched,switched+5,0LL))
            throw logic_error("grade counts");
        if(use>=3&&checks!=1LL*k*(k+1)/2+queries)throw logic_error("mismatched queries");
        stats();
        cout<<"F blocks "<<dims<<" "<<use<<" "<<margin<<" "<<minimum<<" "<<covered<<" "<<missing<<" "<<signature_path;
        for(long long v:sizes)cout<<" "<<v;
        for(long long v:switched)cout<<" "<<v;
        cout<<char(10)<<"F grade "<<pad;
        for(int i=2;i<=8;i++)cout<<" "<<grade[i];
        cout<<char(10)<<"F goals "<<base_goal<<" "<<fast_goal<<" "<<full_goal<<" "<<end_time<<char(10);
        cout<<"F m "<<path<<" "<<trace<<" "<<valid<<" "<<tau<<" "<<B<<" "<<L<<" "<<actual<<char(10);
        cout<<"F addr "<<width-chunklog<<" "<<scans;
        for(int j=0;j<scans;j++)cout<<" "<<(offsets[j]>>chunklog);
        cout<<char(10);
    }
};
#ifndef TILES_LIBRARY
int main(int argc,char**argv){
    try{
        if(argc<5)throw runtime_error("tiles H method seed seconds [origin] [rounds]");
        double start=argc>=6&&stod(argv[5])!=0?stod(argv[5]):now();cout<<setprecision(12);
        auto s=make_unique<Tiles>(argv[1],stoull(argv[3]),start,stod(argv[4]));
        if(argc>=7&&stoll(argv[6]))s->budget_bases=stoll(argv[6]);
        s->run_t(argv[2]);
    }catch(const exception&e){cerr<<e.what()<<endl;return 2;}return 0;
}
#endif


// ===== tangent.cpp =====
#include <numeric>
#if defined(__BMI2__)
#include <immintrin.h>
#endif
// Move-by-move controls. All potential values are precomputed in tables.
// The same machine code performs proposals, acceptance, and candidate tests.
#define TEMPER_LIBRARY

struct EqualWalk:Temper{
    using Temper::Temper;
    // Expected sign of the intersection of a fixed u-subset and a random w-subset.
    static double character(int n,int w,int u){
        if(u==0)return 1;
        if(n<1||u>n||w<0||w>n)throw logic_error("character parameters");
        double a=1.,b=1.-2.*w/n;
        for(int j=1;j<u;j++){
            double v=((n-2.*w)*b-j*a)/(n-j);a=b;b=v;
        }
        return b;
    }
    static double divergence(double u,double p){
        return u*log(u/p)+(1.-u)*log((1.-u)/(1.-p));
    }
    int kind=0;
    long long ordinary=0,missing=0;
    mt19937_64 extra;
    uint16_t pairs[32768]{};
    U challenge=70253851;
    inline void hash(U x){challenge=(challenge^x)*0x100000001b3ULL;}
    template<bool common>inline void full(){
        int start=windows()%k;
        for(int j=0;j<k;j++){rowid[j]=start;if(++start==k)start=0;}
        int off=offset();
        for(int j=0;j<k;j++){
            U x=a[rowid[j]].slice(off);
            sig[j]=x&mask;
        }
        memset(table,0,B*sizeof(U));
        for(int i=1;i<L;i++)for(int j=0;j<i;j++)
            table[sig[i]^sig[j]]=U((i<<8)|j);
        int M=bin(L),id=extra()%M,delta;
        do{delta=1+int(extra()%(M-1));}while(gcd(delta,M)!=1);
        hash(id);hash(delta);hash(rowid[0]);hash(off);
        for(int j=L+1;j<k;j++){
            U x=sig[j];
            for(int i=L;i<j;i++){
                U entry=table[x^sig[i]];
                const U uniform_pair=pairs[id];
                id+=delta;if(id>=M)id-=M;
                ordinary+=bool(entry);
                missing+=!entry;
                U left=common||!entry?uniform_pair:entry;
                if(check){
                    if(!(0<(left>>8)&&(left>>8)<U(L)&&(left&255)<(left>>8)))throw logic_error("bad pair");
                    if constexpr(common)hash((left<<32)|(U(j)<<16)|i);
                }
                check4(left,j,i);
            }
        }
        inserts+=M;queries+=bin(k-L);quick+=bin(k-L);
    }

// ===== tangent.inc =====
// One factor per pivot position in the Harris product lower bound.
// All continuous calculations are done in setup. Summing the local
// logarithms on an integer grid makes reversal of each move exact.
static constexpr int Hunit=4096, Hstop=10*Hunit;
int nbr[M][Dmax]{},dlog[M][Dmax+1]{},dvalue[M][Dmax+1]{};
int star[N]{},isP[N]{},sat[Hstop+1]{};
bool onStar=false;
int thetaStar=45,tiltStar=0,strength=0;
long long stars=0,n1sum=0,n2sum=0,n3sum=0,Sbase=0;
double truthSum=0;
void reset_star(){
    fill_n(isP,n,0);fill_n(star,n,0);
    for(int j=0;j<r;j++)isP[p[j]]=1;
    Sbase=0;
    for(int j=0;j<m;j++){
        Sbase+=dvalue[j][cnt[j]];
        for(int s=0;s<len[j];s++)star[nbr[j][s]]+=dlog[j][cnt[j]];
    }
    for(int j=0;j<r;j++)Sbase+=sat[min(Hstop,star[p[j]])];
}
void star_config(const string &x){
    string u=x.substr(3);replace(u.begin(),u.end(),'_',' ');
    istringstream v(u);v>>thetaStar>>tiltStar>>strength;
    if(!v||thetaStar<=0||thetaStar>300||tiltStar<0||tiltStar>24||strength>300||strength<0)throw runtime_error("Harris settings");
    int plane=0;
    if(v>>plane)if(plane<0||plane>4||(plane>=2&&!tiltStar))throw runtime_error("invalid plane");
    onStar=(strength!=0&&!plane);
    const double rho=exp(-thetaStar*.01),psi=1.-min(.95,2.*tiltStar/k);
    const double scale=50*S,c=strength/100.,coef=(1-rho)/(1+rho);
    // 0 uses the full column term. 1 uses f>=0. A tangent to
    // f(z)=log(1+c*exp(-z)) at 2,4,6 is valid when all z are finite.
    const double slope=plane<2?0.: -coef/(exp(2.*(plane-1))+coef);
    for(int j=0;j<m;j++){
        int z=0;
        for(int i=0;i<n;i++)if(h[j].at(i))nbr[j][z++]=i;
        if(z!=len[j])throw logic_error("neighbours");
        for(int t=0;t<=len[j];t++){
            double b=pow(rho,t)*pow(psi,len[j]-t);
            double a=t>0?min(1.,b/rho):1.;
            dlog[j][t]=a>.99999?Hstop:int(lround(Hunit*log((1+a)/(1-a))));
            dvalue[j][t]=int(lround(scale*(log1p(b)+c*t*(log1p(a)-log1p(b)))));
            if(t&&plane>=2){
                if(a>=1.)throw logic_error("infinite potential");
                double f=log1p(a)-log1p(b)+slope*(log1p(a)-log1p(-a));
                dvalue[j][t]=int(lround(scale*(log1p(b)+c*t*f)));
            }
            if(t)inc[j][t]=dvalue[j][t]-dvalue[j][t-1];
        }
    }
    for(int i=0;i<=Hstop;i++)sat[i]=int(lround(scale*c*log1p(coef*exp(-i/double(Hunit)))));
    reset_star();
}
inline int swap_star(int oldcol,int newcol){
    int q=sat[min(Hstop,star[newcol])]-sat[min(Hstop,star[oldcol])];
    isP[oldcol]=0;isP[newcol]=1;
    for(int side=0;side<2;side++){
        const int change=side?1:-1;const int v=side?newcol:oldcol;
        for(int s=0;s<d[v];s++){
            int b=nn[v][s];int t=cnt[b];cnt[b]+=change;
            q+=dvalue[b][cnt[b]]-dvalue[b][t];
            int delta=dlog[b][cnt[b]]-dlog[b][t];
            for(int w=0;w<len[b];w++){
                int a=nbr[b][w];int k0=star[a];int k1=k0+delta;star[a]=k1;
                q+=isP[a]*(sat[min(Hstop,k1)]-sat[min(Hstop,k0)]);
            }
        }
    }
    Sbase+=q;
    return q;
}
void audit_star(){
    if(!onStar)return;
    for(int j=0;j<r;j++)if(!isP[p[j]])throw logic_error("missing pivot");
    for(int j=0;j<k;j++)if(isP[f[j]])throw logic_error("extra pivot");
    long long value=0;
    for(int j=0;j<m;j++)value+=dvalue[j][cnt[j]];
    for(int v=0;v<n;v++){
        int z=0;
        for(int u=0;u<d[v];u++)z+=dlog[nn[v][u]][cnt[nn[v][u]]];
        if(z!=star[v])throw logic_error("star sum");
        if(isP[v])value+=sat[min(Hstop,z)];
    }
    if(value!=Sbase)throw logic_error("star energy");
}
void stratify(){
    // Diagnostic sampled every 32 steps, never used for search.
    ++stars;
    for(int j=0;j<m;j++){n1sum+=cnt[j]==1;n2sum+=cnt[j]==2;n3sum+=cnt[j]==3;}
    if(onStar)truthSum+=Sbase;
}




// ===== family.inc =====
// Policies for basis exchanges. A small table of increments is built once
// from features of H alone. There is no model evaluation in the search loop.
void fit_parameters(){
    string family;int nparam;
    if(!(cin>>family>>nparam)||nparam<0||nparam>96)throw logic_error("policy input");
    double z[96]{};
    for(int i=0;i<nparam;i++)if(!(cin>>z[i])||!isfinite(z[i])||abs(z[i])>50)throw logic_error("policy weights");
    bool pair=family=="P",logit=family=="L",single=family=="S",increment=family=="T",net=family=="N";
    if(!(pair||logit||single||increment||net))throw logic_error("model");
    if(nparam!=(net?42:increment?9:4))throw logic_error("model dimension");
    double ones=accumulate(d,d+n,0),av=ones/m,deg=ones/n,sv=0,sr=0;
    for(int i=0;i<n;i++)sv+=pow(d[i]-deg,2);
    for(int j=0;j<m;j++)sr+=pow(len[j]-av,2);
    double cv=sqrt(sv/n)/deg,cr=sqrt(sr/m)/av,fraction=double(r-1)/(n-2);
    double scale=exp(clamp(.55*z[0],-2.8,2.8)),theta=.45*exp(clamp(.43*z[1],-2.,1.5));
    // Weights at zero reproduce rich (P) and the static log potential (L,T,N).
    beta=pair?75:100;
    for(int i=0;i<n;i++)field[i]=pair?-int(lround(S*scale*(1.5+z[3])*d[i])):0;
    int increments[Dmax+1][Dmax+1]{};bool computed[Dmax+1]{};
    for(int j=0;j<m;j++){
        int ell=len[j];
        if(!computed[ell]){
            computed[ell]=true;
            const double mu=(ell-1)*fraction;
            double learned=0;
            auto value=[&](int t){
                double a=t;
                if(pair)return scale*(.5*a*(a-1)-a*mu+(t==1?1.5+2*z[1]:0.)+.4*z[2]*a*(ell-av));
                if(single)return scale*(4.*(t==1)+2.*z[1]*(t==2)+.45*z[2]*a*(ell-av)+.9*z[3]*a);
                if(logit)return 50.*scale*log1p(exp(-theta*a))+.35*z[2]*(ell-av)*a+1.5*z[3]*a;
                if(t>=2&&increment)
                    learned+=1.35*z[min(6,t-2)]+.45*z[7]*(ell-av)+z[8];
                if(t>=2&&net){
                    // Four hidden tanh units. The scalar output is a correction to
                    // the energy increment, shared over all checks of this length.
                    double features[]={1.,(a-1.-mu)/2.,t==2?1.:0.,.4*(ell-av),
                            deg-4.,4.*(fraction-.5),4.*cv,4.*cr,3.*(double(ell)/av-1.)};
                    double out=.7*z[40]+.3*z[41]*(ell-av);
                    for(int i=0;i<4;i++){
                        double x=0;
                        for(int j1=0;j1<9;j1++)x+=.48*z[10*i+j1]*features[j1];
                        out+=1.65*z[10*i+9]*tanh(x);
                    }
                    learned+=out;
                }
                return 50.*log1p(exp(-.45*a))+learned;
            };
            long prev=lround(S*value(0));
            for(int t=1;t<=ell;t++){
                long cur=lround(S*value(t));long change=cur-prev;prev=cur;
                if(abs(change)>2500000)throw logic_error("increment overflow");
                increments[ell][t]=int(change);
            }
        }
        for(int t=1;t<=ell;t++)inc[j][t]=increments[ell][t];
    }
    for(int i=0;i<=SZ;i++)probs[i]=exp(-beta*i/(100.*S));
}



// ===== foldtest.inc =====
// An optional projection for a sparse walk. Rows are in systematic coordinates.
// Mark a residual position if an even number of sampled rows need not vanish
// there (the sampled bits are not constant). Sampling is kept off the walk RNG.
bool toprule=false;long long fallback=0,floor_checks=0;U ranktrace=456789;
int slots=0,observe=0,padding=0,scorebits=64,population=0;
long long active_sum=0,fills=0,thin=0,hitgrades[5]{};
mt19937_64 observer;
alignas(64) U packedkey[N]{};
alignas(64) uint16_t ids[65536]{},curs[65536]{};
struct Segment{int block,pos;U mask;};
struct Gather{
    Segment field[40]{};
    int used=0,need;
    explicit Gather(int n):need(n){}
    void feed(int y,U&u){
        if(!u||!need)return;
        U z=u;
        int d=pop(z);
        if(d>need){
            int q=need;z=0;
            while(q--){z|=u&-u;u&=u-1;}
            d=need;
        }else u=0;
        field[used++]={y,d,z};need-=d;
    }
    void close(){
        if(need)throw logic_error("not enough bits");
        int shift=0;
        for(int i=0;i<used;i++){
            int t=field[i].pos;
            field[i].pos=shift;shift+=t;
        }
    }
    static inline U select(U v,U m){
#if defined(__BMI2__)
        return _pext_u64(v,m);
#else
        U x=0,e=1;
        while(m){if(v&(m&-m))x|=e;e<<=1;m&=m-1;}
        return x;
#endif
    }
    inline U operator()(const Bits&x)const{
        U v=0;
        for(int i=0;i<used;i++)v|=select(x.w[field[i].block],field[i].mask)<<field[i].pos;
        return v;
    }
};
void schedule(){
    int first=int(windows()%k);
    for(int j=0;j<k;j++){rowid[j]=first;if(++first==k)first=0;}
    U off=windows();
    if(padding&1)rowid[L-1]=k;
    if(padding&2)rowid[k-1]=k;
    if(!observe){
        int pos=off%(r-width-scorebits+1);
        for(int j=0;j<k;j++){
            auto&x=a[rowid[j]];
            packedkey[j]=x.slice(pos)&mask;
            sig[j]=x.slice(pos+width)&(~U(0)>>(64-scorebits));
        }
        active_sum+=r;
        return;
    }
    int w=(r+63)/64;U sample[16]{},remain[16]{};
    int start=off%w;
    int count=observe==1?0:observe==2||observe==5?8:observe==3?4:16;
    if(observe==1&&toprule)count=8;
    int q[16]{};for(int v=0;v<count;v++)q[v]=observer()%k;
    for(int h=0;h<w;h++){
        U z=0,m=~U(0);
        if(h+1==w&&r%64)m>>=64-r%64;
        for(int t=1;t<count;t++)z|=a[q[t]].w[h]^a[q[0]].w[h];
        if(!count)z=m;
        int v=pop(z&m);
        active_sum+=v;
        if(observe==5)z=~z;
        if(observe==1)z=m;
        sample[h]=m&z;remain[h]=m&~z;
    }
    Gather key(width),bits(scorebits);
    int h=start;
    for(int j=0;j<2*w&&bits.need;j++){
        U&x=j<w?sample[h]:remain[h];
        key.feed(h,x);bits.feed(h,x);
        if(++h==w)h=0;
        if(j+1==w&&bits.need)thin++;
    }
    key.close();bits.close();
    for(int j=0;j<k;j++){
        auto&v=a[rowid[j]];packedkey[j]=key(v);sig[j]=bits(v);
    }
}
template<int D> inline void account(int z,int i,int j){
    if(!z)throw logic_error("zero id");
    if(check&&(!(0<=(z&255)&&(z&255)<(z>>8)&&(z>>8)<L&&L<=j&&j<i&&i<k)))throw logic_error("index");
    int p0=rowid[z>>8],p1=rowid[z&255],p2=rowid[i],p3=rowid[j];
    const int d=4-int(p0==k)-int(p2==k);
    checks++;hitgrades[d]++;
    int w=d;
    for(int b=0;b<D;b++)w+=pop(a[p0].w[b]^a[p1].w[b]^a[p2].w[b]^a[p3].w[b]);
    if(w<best||w<=tie_limit){
        int ix[4],h=0;
        if(p0!=k)ix[h++]=p0;
        ix[h++]=p1;
        if(p2!=k)ix[h++]=p2;
        ix[h++]=p3;
        if(h!=d)throw logic_error("bad weight");
        Bits x=a[p0];x.add(a[p1]);x.add(a[p2]);x.add(a[p3]);
        output(x,d,ix,w);
    }
}
template<int D>inline void joined(int addr,int i,int j){
    int z=ids[addr];if(z)account<D>(z,i,j);
}
template<int D,int G,bool top=false>inline void stream(){
    constexpr int K=G==16?16:min(8,G);
    if constexpr(G>1)memset(curs,0,B/K*sizeof(uint16_t));
    memset(ids,0,B*sizeof(uint16_t));
    for(int i=1;i<L;i++){
        U x=packedkey[i],y=sig[i];
        for(int j=0;j<i;j++){
            unsigned s=x^packedkey[j];
            if constexpr(G>1)s=(s&~unsigned(K-1))+(curs[s/K]++&(K-1));
            ids[s]=(i<<8)|j;table[s]=y^sig[j];
        }
    }
    if(check)for(int j=0;j<B;j++)fills+=bool(ids[j]);
    int id=0,delta=0,M=bin(L);
    if constexpr(top){
        id=extra()%M;
        do{delta=1+int(extra()%(M-1));}while(gcd(delta,M)!=1);
        ranktrace=(ranktrace^U(id)) * 1099511628211ULL;ranktrace=(ranktrace^U(delta)) * 1099511628211ULL;ranktrace=(ranktrace^U(rowid[0]))*1099511628211ULL;
    }
    for(int i=L+1;i<k;i++){
        U x=packedkey[i],y=sig[i];
        for(int j=L;j<i;j++){
            unsigned s=(x^packedkey[j])&~unsigned(K-1);
            U z=y^sig[j];
            if constexpr(top){
                static_assert(G==8);
                unsigned best=~0u;
                for(int h=0;h<8;h++){
                    unsigned pc=pop(z^table[s+h]);
                    unsigned key=((ids[s+h]?pc:128u)<<3)|unsigned(h);
                    best=min(best,key);
                }
                int left=ids[s+(best&7)];
                fallback+=int(!left);
                if(!left)left=pairs[id];
                id+=delta;if(id>=M)id-=M;
                account<D>(left,i,j);
            }else if constexpr(G==1){
                if(__builtin_expect(pop(table[s]^z)<=tau,0))joined<D>(s,i,j);
            }else{
                U matches=0;
#if defined(__AVX512VPOPCNTDQ__) && !defined(SCALAR)
                __m512i v=_mm512_set1_epi64(z),lim=_mm512_set1_epi64(tau);
#pragma GCC unroll 8
                for(int h=0;h<G;h+=8){
                    unsigned pos=h/K?s^(K<<(h/K-1)):s;
                    auto diff=_mm512_xor_si512(v,_mm512_load_si512(table+pos+(h%K)));
                    auto hits=_mm512_cmp_epu64_mask(_mm512_popcnt_epi64(diff),lim,_MM_CMPINT_LE);
                    matches|=U(hits)<<h;
                }
#else
                for(int h=0;h<G;h++){
                    unsigned pos=h/K?s^(K<<(h/K-1)):s;
                    matches|=U(pop(z^table[pos+(h%K)])<=tau)<<h;
                }
#endif
                while(matches){
                    int h=__builtin_ctzll(matches);matches&=matches-1;
                    unsigned pos=h/K?s^(K<<(h/K-1)):s;
                    joined<D>(pos+(h%K),i,j);
                }
            }
        }
    }
    inserts+=bin(L);queries+=bin(k-L);quick+=1LL*G*bin(k-L);
}
template<int D>void batch(){
    if(!kind){
        if(!slots)projection<0>();
        else{
            schedule();
            if(toprule)stream<D,8,true>();
            else if(slots==1)stream<D,1>();
            else if(slots==8)stream<D,8>();
            else if(slots==16)stream<D,16>();
            else if(slots==32)stream<D,32>();
            else if(slots==64)stream<D,64>();
            else throw logic_error("slots");
        }
    }else if(kind==1)full<false>();
    else full<true>();
}
double density=-1.;int tune=100,cycle=2048;
void config(string &method,U seed){
    auto h=method.find('-',2);
    if(h==string::npos)return;
    string s=method.substr(h+1);method.resize(h);
    replace(s.begin(),s.end(),'-',' ');
    istringstream opt(s);
    int ratio,setting;
    opt>>slots>>observe>>padding>>setting>>ratio>>scorebits>>steps>>cycle>>tune;
    if(!opt||observe>5||observe<0||padding<0||padding>3||scorebits<32||
       scorebits>64||setting<1||setting>36||ratio<15||ratio>400||steps<1||
       steps>8192||cycle<1||tune>600||tune<5)throw logic_error("settings");
    tau=setting;restartEvery=cycle;
    if(slots){
        int lo=slots==64?10:slots==32?6:5;
        width=clamp(int(round(log2(max(1,bin(min(256,k/2)))*ratio/100.))),lo,min(16,r-scorebits));
        if(slots==64&&width<10)throw logic_error("address");
    }
    observer.seed(seed^14893667099391ULL);
    a[k]=Bits{};
}
void rescale(){
    for(int i=0;i<=SZ;i++)probs[i]=exp(-beta*double(tune)*i/(10000.*S));
}
void finish(){
    if(slots&&!kind&&checks!=1LL*k*(k+1)/2+hitgrades[2]+hitgrades[3]+hitgrades[4])throw logic_error("wrong count");
    cout<<"F mask "<<slots<<" "<<observe<<" "<<padding<<" "<<scorebits<<" "<<tau<<" "<<width<<" "<<steps<<" "<<restartEvery<<" "<<tune
        <<" "<<hitgrades[2]<<" "<<hitgrades[3]<<" "<<hitgrades[4]<<" "<<active_sum<<" "<<thin<<" "<<fills<<char(10);
}


    void runenergy(string method,U seed,vector<Bits> guide={}){
        if(method.rfind("top-",0)==0){toprule=true;method.replace(0,3,"hit");}
        size_t pos=method.find('-');
        string ctl=method.substr(0,pos);
        kind=ctl=="hit"?0:ctl=="all"?1:ctl=="common"?2:-1;
        if(kind<0||pos==string::npos)throw logic_error("mode");
        method="e-"+method.substr(pos+1);
        extra.seed(seed^0xeaa63d2c07bb0939ULL);
        steps=128;focus=1;tau=12;restartEvery=2048;board=0;
        beta=50;center=45;tilt=0;potential=0;
        if(!guide.empty())h.swap(guide);
        graph(seed);
        config(method,seed);
        double base=(1-exp(-.45))/2,fixed=4./k;
        double z=0.;int w=0;
        while(w<n/2&&z<r*log(2.)){
            ++w;z+=log((n-w+1.)/w);
        }
        double degree=double(accumulate(d,d+n,0))/n;
        double rho=clamp((w*clamp((degree-2.)/3.,.3,1.)-4.)/r,.075,.32);
        double x=rho,y=fixed;
        if(method=="e-corr"){
            // A fixed pair of saddle parameters for the initial observed slot counts.
            // The active walk still only uses an integer increment lookup.
            int bins[Dmax+1][Dmax+1]{};
            for(int j=0;j<m;j++)bins[cnt[j]][len[j]-cnt[j]]++;
            auto calibrate=[&](bool e){
                double l=.000001,h=.49999;
                for(int k1=0;k1<28;k1++){
                    double a=(l+h)*.5,b=e?y:x,impact=0.;
                    for(int i=1;i<=Dmax;i++)for(int j=0;j<=Dmax-i;j++){
                        int number=e?bins[i][j]:bins[j][i];if(!number)continue;
                        double c=pow(1.-2.*a,i-1)*pow(1.-2.*b,j);
                        impact+=i*number*(a*(1.-c)/(1.+(1.-2.*a)*c)-(e?rho:fixed));
                    }
                    if(impact<0)l=a;else h=a;
                }
                return (l+h)*.5;
            };
            for(int j=0;j<6;j++){x=calibrate(true);y=calibrate(false);}
        }
        if(method.rfind("e-h",0)==0)star_config(method);
        else if(method=="e-policy")fit_parameters();
        else if(method=="e-pair"||method=="e-rich"||method=="e-center"||method=="e-zero"){
            const int U0=method=="e-pair"||method=="e-zero"?0:100;
            const int A=method=="e-rich"?150:0;
            beta=method=="e-zero"?0:75;
            for(int j=0;j<m;j++){
                auto g=[&](int t){
                    double mu=double(r-1)/(n-2)*(len[j]-1)*U0/100.;
                    double value=.5*t*(t-1)-t*mu;
                    if(method=="e-rich")value+=t==1?1.5:0.;
                    return int(lround(S*value));
                };
                for(int t=1;t<=len[j];t++)inc[j][t]=g(t)-g(t-1);
            }
            for(int i=0;i<n;i++)field[i]=-int(lround(S*(A/100.)*d[i]));
            for(int i=0;i<=SZ;i++)probs[i]=exp(-beta*i/(100.*S));
        }else if(method=="e-fixed"||method=="e-rate"||method=="e-corr"){
            int target=clamp(int(lround(r*(method=="e-fixed"?base:rho))),1,r-1);
            for(int j=0;j<m;j++){
                auto g=[&](int t){
                    int h=len[j]-t;
                    double val;
                    if(method=="e-corr"){
                        val=log1p(pow(1-2*x,t)*pow(1-2*y,h))+t*divergence(rho,x)+h*divergence(fixed,y);
                    }else{
                        double u=character(r,target,t)*character(k,4,h);
                        val=log1p(clamp(u,-.99999999,1.));
                    }
                    return int(lround(S*50.*val));
                };
                for(int t=1;t<=len[j];t++)inc[j][t]=g(t)-g(t-1);
            }
        }else if(method=="e-anti"){
            for(int j=0;j<m;j++)for(int t=1;t<=len[j];t++)inc[j][t]=-inc[j][t];
        }else if(method!="e-log")throw runtime_error("unknown energy");
        if(!guide.empty())h.swap(guide);
        rescale();
        int attempts=steps;steps=0;choose(0);steps=attempts;
        if(slots)fill(table,table+B,U(0));
        singles_pairs();
        if(L<4||L>256)throw logic_error("left size");
        if(toprule&&slots!=8)throw logic_error("only K8 top");
        if(getenv("QUOTA_FULL")&&budget_bases>0&&slots==8&&tau==18&&!toprule)floor_checks=checks+1000000;
        int s=0;for(int i=1;i<L;i++)for(int j=0;j<i;j++)pairs[s++]=(i<<8)|j;
        if(s!=bin(L))throw logic_error("pair count");
        if(getenv("QUOTA_WALL")&&budget_bases==0)limit=wall_target;
        while((elapsed()<wall_target||bases<budget_bases||checks<floor_checks)&&!timeup()&&best>1){
            if(r<=128)walk<2>();else if(r<=256)walk<4>();else if(r<=512)walk<8>();else walk<16>();
            if(r<=128)batch<2>();else if(r<=256)batch<4>();else if(r<=512)batch<8>();else batch<16>();
            if(check){
                validate_basis();audit_star();
                int save[M];copy(cnt,cnt+m,save);update_counts();
                if(!equal(cnt,cnt+m,save))throw logic_error("pivot count");
            }
            if((bases&31)==1)stratify();
            if(bases==budget_bases){
                cout<<"F fallback "<<fallback<<" "<<ranktrace<<char(10);
                if(kind&&(ordinary+missing!=queries||queries+1LL*k*(k+1)/2!=checks))throw logic_error("fixed checks");
                cout<<"F same "<<kind<<" "<<ordinary<<" "<<missing<<" "<<challenge<<"\n";
                cout<<"F fixed "<<bases<<" "<<proposed<<" "<<legal<<" "<<passed<<" "<<inserts<<" "<<queries
                    <<" "<<quick<<" "<<checks<<" "<<best<<" "<<elapsed()<<"\n";
            }
        }
        if(bases<budget_bases||checks<floor_checks)throw logic_error("fixed budget incomplete");
        cout<<"F top "<<toprule<<" "<<fallback<<" "<<floor_checks<<" "<<ranktrace<<char(10);
        if(toprule&&checks!=1LL*k*(k+1)/2+queries)throw logic_error("top checks");
        cout<<"F star "<<stars<<" "<<n1sum<<" "<<n2sum<<" "<<n3sum<<" "<<truthSum<<char(10);
        finish();stats();cout<<"B "<<proposed<<" "<<legal<<" "<<passed<<"\n";
        cout<<"F end "<<rho<<" "<<fixed<<" "<<x<<" "<<y<<"\n";
    }
    template<int W> inline void walk(){
        if(bases && bases%restartEvery==0){
            restart();update_counts();if(onStar)reset_star();
        }else for(int c=0;c<steps;c++){
            const int i=draw(k),j=draw(r);
            proposed++;
            if(!a[i].at(j))continue;
            legal++;
            int q;
            if(onStar)q=swap_star(p[j],f[i]);
            else {q=decrease(p[j]);q+=increase(f[i]);}
            if(q<0 && unit()>=(-q<=SZ?probs[-q]:exp(double(beta)*tune*q/(10000.*S)))){
                if(onStar){
                    int reverse_delta=swap_star(f[i],p[j]);if(check&&reverse_delta!=-q)throw logic_error("inconsistent reversal");
                }else{decrease(f[i]);increase(p[j]);}continue;
            }
            exchange<W>(i,j);
        }
        bases++;
    }
    double wall_target=0.;
};
#ifndef FOLD_LIBRARY
int main(int argc,char**argv){
    try{
        if(argc<6)throw runtime_error("energetic H method seed seconds origin [rounds]");
        const U seed=stoull(argv[3]);const double wall=stod(argv[4]);
        auto v=make_unique<EqualWalk>(argv[1],seed,stod(argv[5])!=0?stod(argv[5]):now(),wall+90);
        cout<<setprecision(12);
        v->budget_bases=argc>6?stoll(argv[6]):4096;
        v->wall_target=wall;
        v->runenergy(argv[2],seed);
    }catch(const exception&e){cerr<<e.what()<<endl;return 2;}
}
#endif


// ===== impulse.cpp =====
// An independent baseline inspired by error-impulse methods for LDPC codes.
// Perturb the all-zero word, run damped min-sum on H, pivot by reliability,
// enumerate all messages within radius two of the hard free-bit estimate.
// Also checks all messages of weight 1 or 2 around zero in this basis.
#define SOLVER_LIBRARY

struct Impulse:Solver{
    using Solver::Solver;
    vector<vector<int>> edges;
    vector<int> variable;
    vector<float> msg,next_msg;
    float prior[N],posterior[N];
    int cycles=8,neg=3,passes=1,qual=0;
    void graph(){
        for(auto &row:h){
            vector<int> e;
            for(int j=0;j<n;j++)if(row.at(j)){e.push_back(variable.size());variable.push_back(j);}
            if(e.size()<2)throw runtime_error("impulse requires at least two columns per row");
            edges.push_back(e);
        }
        msg.resize(variable.size());next_msg.resize(variable.size());
    }
    void bp(int* ids){
        iota(ids,ids+n,0);shuffle(ids,ids+n,moves);
        uniform_real_distribution<float> noise(-.42f,.42f);
        for(int i=0;i<n;i++)prior[i]=1.f+noise(moves);
        for(int j=0;j<neg;j++)prior[ids[j]]=j?(-4.f+noise(moves)):-25.f;
        fill(msg.begin(),msg.end(),0.f);
        copy(prior,prior+n,posterior);
        for(int t=0;t<cycles;t++){
            for(const auto& row:edges){
                float a=1000.f,b=1000.f;int minid=-1;unsigned sign=0;
                for(int e:row){
                    float q=posterior[variable[e]]-msg[e];sign^=unsigned(q<0);
                    float v=fabs(q);
                    if(v<a){b=a;a=v;minid=e;}else if(v<b)b=v;
                }
                for(int e:row){
                    float q=posterior[variable[e]]-msg[e];
                    float v=(e==minid?b:a);
                    float s=(sign^unsigned(q<0))?-v:v;
                    next_msg[e]=.25f*msg[e]+.75f*.78f*clamp(s,-8.f,8.f);
                }
            }
            msg.swap(next_msg);
            copy(prior,prior+n,posterior);
            for(size_t e=0;e<variable.size();e++)posterior[variable[e]]+=msg[e];
        }
        sort(ids,ids+n,[&](int a,int b){
            float x=posterior[a],y=posterior[b];
            return qual==1?x<y:fabs(x)<fabs(y);
        });
    }
    void basis_from(const int* ids){
        vector<Bits> rows=h;r=k=0;
        for(int x=0;x<n;x++){
            int c=ids[x],i=r;
            while(i<int(rows.size())&&!rows[i].at(c))i++;
            if(i==int(rows.size())){f[k++]=c;continue;}
            swap(rows[i],rows[r]);p[r]=c;
            for(int j=0;j<int(rows.size());j++)if(j!=r && rows[j].at(c))rows[j].add(rows[r]);
            r++;
        }
        for(int i=0;i<k;i++){
            a[i]=Bits{};
            for(int j=0;j<r;j++)if(rows[j].at(f[i]))a[i].flip(j);
        }
        ++bases;
    }
    void local(){
        bool take[N]{};Bits v;int count=0;
        for(int i=0;i<k;i++)if(posterior[f[i]]<0){take[i]=true;v.add(a[i]);++count;}
        auto visit_trial=[&](Bits z,int w,int i,int j){
            if(w<=0)return;
            int value=w+z.wt();checks++;
            if(value<best){
                int y[N],t=0;
                for(int u=0;u<k;u++)if(take[u]^bool(i==u)^bool(j==u))y[t++]=u;
                if(t!=w)throw logic_error("inconsistent free weight");
                output(z,w,y,value);
            }
        };
        if(!count)return;
        visit_trial(v,count,-1,-1);
        for(int i=0;i<k;i++){
            Bits t=v;t.add(a[i]);int u=count+(take[i]?-1:1);
            visit_trial(t,u,i,-1);
            for(int j=0;j<i;j++){
                Bits y=t;y.add(a[j]);visit_trial(y,u+(take[j]?-1:1),i,j);
            }
        }
    }
    void execute(string opts,vector<Bits> guide={}){
        replace(opts.begin(),opts.end(),'-',' ');
        istringstream opt(opts);string name;
        opt>>name>>neg>>cycles>>qual>>passes;
        if(!opt||neg<0||neg>n||cycles<0||qual<0||qual>1||passes<0||r<64)throw runtime_error("impulse i-count-iters-order-sweeps");
        if(!guide.empty())h.swap(guide);
        graph();
        if(!guide.empty())h.swap(guide);
        width=0;tau=13;split=50;choose(3);
        singles_pairs();
        int ids[N];
        while(!timeup()&&bases<budget_bases&&best>1){
            bp(ids);basis_from(ids);
            if(check)validate_basis();
            local();singles_pairs();
            if(passes){
                for(int i=1;i<k;i++){
                    int j=windows()%(i+1);swap(a[i],a[j]);swap(f[i],f[j]);
                }
                if(check)validate_basis();
            }
            for(int s=0;s<passes && !timeup();s++)sweep<3>();
        }
        stats();
    }
};

// ===== route.inc =====
// A policy acts only on the supplied binary check matrix. No target, family
// label or training-set index is available to it.
#include "quotalaw.hpp"
#include "geoblocks.hpp"
#include "packscore.hpp"
struct Bundle: Matched {
    using Matched::Matched;
    int family=0,chunklog=3,scans=1;
    // Equal nonzero generator columns give identical bits of every codeword.
    // Keep one movable coordinate from each class. The objective and H never change.
    int scheme=0,intensity=0,live=0,classes=0,heavy=0,zeros=0,rwidth=0,nfixed=0;
    int label[N]{},mult[N+1]{},mobile[N]{};
    bool fixedrow[N]{};
    mt19937_64 setup_rng;
    long long changes=0,proposed=0,excess=0,over=0;
    uint64_t prob[N+1]{};
    void detect(){
        if(!scheme){rwidth=live=r;return;}
        using col=array<U,8>;
        vector<col> g(n,col{});
        for(int i=0;i<k;i++){
            g[f[i]][i>>6]|=1ULL<<(i&63);
            for(int j=0;j<r;j++)if(a[i].at(j))g[p[j]][i>>6]|=1ULL<<(i&63);
        }
        vector<int> h(n);iota(h.begin(),h.end(),0);
        sort(h.begin(),h.end(),[&](int i,int j){return g[i]<g[j];});
        int old=-1;
        for(int x:h){
            if(g[x]==col{}){label[x]=0;zeros++;continue;}
            if(old<0||g[old]!=g[x])classes++;
            old=x;label[x]=classes;mult[classes]++;
        }
        for(int z=1;z<=classes;z++)heavy+=mult[z]>=2;
        if(classes<k)throw logic_error("inconsistent classes");
        live=classes-k;rwidth=scheme==4||scheme==6?r:live;
        if(rwidth<width+64)rwidth=r;
        for(int x=1;x<=n;x++)prob[x]=U(ldexp(exp(-.01*intensity*x),63));
        setup_rng=windows;setup_rng.discard(123);
    }
    template<int D> inline void pivot(int i,int j){
        if(!a[i].at(j))throw logic_error("illegal move");
        Bits t=a[i];t.flip(j);
        const U bit=U(1)<<(j&63);
        for(int b=0;b<k;b++){
            U q=U(0)-U((a[b].w[j>>6]&bit)!=0);
            for(int l=0;l<D;l++)a[b].w[l]^=t.w[l]&q;
        }
        a[i]=t;a[i].flip(j);swap(f[i],p[j]);swaps++;
    }
    vector<int> histogram,want,group_list;
    vector<vector<int>> qr,qc;
    long long schedule_count=0,missed=0,overlap=0,obligatory=0,marks=0;
    double lambda=0.,ratio_quota=0.,mean_word=0.;
    vector<double> rates;
    vector<vector<long double>> completions;
    vector<int> types;
    mt19937_64 policy_rng;
    vector<int> uniform_composition(){
        // Uniform on feasible integer count vectors, to rounding of the PRNG draw.
        vector<int> picked(n+1);int left=k;
        for(int i=0;i<int(types.size());i++){
            int j=types[i],end=min(histogram[j],left);
            long double x=generate_canonical<long double,64>(policy_rng)*completions[i][left];
            int last=-1;
            for(int t=0;t<=end;t++){
                long double ways=completions[i+1][left-t];
                if(ways<=0)continue;
                last=t;
                if(x<ways)break;
                x-=ways;
            }
            if(last<0)throw logic_error("infeasible quota");
            picked[j]=last;left-=last;
        }
        if(left)throw logic_error("inconsistent quota");
        return picked;
    }
    void configure_alloc(){
        if(scheme<8)return;
        histogram.assign(n+1,0);
        for(int i=1;i<=classes;i++)histogram[mult[i]]++;
        allocation::Law law(histogram,k,scheme,intensity);
        lambda=law.lambda;ratio_quota=law.scale;mean_word=law.delta;
        want=law.q;types=law.active;
        mt19937_64 origin=setup_rng;
        setup_rng.seed(origin()^0x8097D1E251B7BEA9ULL);
        policy_rng.seed(origin()^0xE044A7BB34DA34C1ULL);
        if(scheme==15||scheme==18){
            int d=int(types.size());
            completions.assign(d+1,vector<long double>(k+1));
            completions[d][0]=1;
            for(int i=d-1;i>=0;i--)for(int s=0;s<=k;s++)
                for(int t=0;t<=min(s,histogram[types[i]]);t++)
                    completions[i][s]+=completions[i+1][s-t];
        }
        rates.resize(n+1);
        qr.resize(n+1);qc.resize(n+1);
        for(int j:law.active){
            rates[j]=law.leave[j]>0.?max(0.,-log(law.leave[j]/histogram[j])):100.;
            cout<<"F quota "<<j<<" "<<histogram[j]<<" "<<want[j]<<" "<<law.prob[j]<<" "<<law.leave[j]<<char(10);
        }
    }
    template<int D>void arrange_quota(){
        vector<int> order,fillers,rows(classes+1,-1),cols(classes+1,-1);
        for(int i=0;i<k;i++)rows[label[f[i]]]=i;
        for(int i=0;i<live;i++)cols[label[p[i]]]=i;
        for(int j=1;j<=classes;j++)
            for(int t=0;t<(scheme==10?mult[j]:1);t++)order.push_back(j);
        shuffle(order.begin(),order.end(),setup_rng);
        bool exact=false;
        vector<int> target=want;
        if(scheme==10){
            vector<int> mark(classes+1);int c=0;
            for(int j:order)if(!mark[j]++)order[c++]=j;
            order.resize(c);
        }else if(scheme==11){
            stable_sort(order.begin(),order.end(),[&](int i,int j){return mult[i]>mult[j];});
        }else if(scheme==16||scheme==17){
            vector<double> arrival(classes+1);
            for(int g:order){
                double r=scheme==16?rates[mult[g]]:pow(double(mult[g]),intensity*.01);
                arrival[g]=r>0.?exponential_distribution<double>(r)(policy_rng):numeric_limits<double>::infinity();
            }
            stable_sort(order.begin(),order.end(),[&](int i,int j){return arrival[i]<arrival[j];});
        }else if(scheme!=9){
            exact=true;
            if(scheme==15||(scheme==18&&policy_rng()%100<intensity*1ULL))target=uniform_composition();
            vector<int> take=target;int c=0;
            for(int g:order){
                if(take[mult[g]]>0){--take[mult[g]];order[c++]=g;}
                else fillers.push_back(g);
            }
            if(c!=k)throw logic_error("incomplete quota");
            order.resize(c);order.insert(order.end(),fillers.begin(),fillers.end());
        }
        // Greedily insert requested representatives. A dependent choice can
        // only be skipped when it is already in the span of earlier choices.
        if(int(order.size())!=classes)throw logic_error("incomplete order");
        int got=0,nat=0;
        vector<int> list(k);iota(list.begin(),list.end(),0);
        shuffle(list.begin(),list.end(),setup_rng);
        for(int z=0;z<classes&&got<k;z++){
            int g=order[z],i=rows[g];
            if(i<0){
                int j=cols[g];if(j<0)throw logic_error("missing class");
                for(int v:list)if(!fixedrow[v]&&a[v].at(j)){
                    int h=label[f[v]];pivot<D>(v,j);
                    cols[h]=j;rows[h]=-1;cols[g]=-1;rows[g]=v;i=v;break;
                }
            }
            if(i>=0){
                if(fixedrow[i])throw logic_error("repeated class");
                fixedrow[i]=true;++got;nat+=z<k;
            }
        }
        if(got!=k)throw logic_error("missing basis");
        ++schedule_count;missed+=nat<k;overlap+=nat;
        fill(fixedrow,fixedrow+k,false);
        for(auto&v:qr)v.clear();
        for(auto&v:qc)v.clear();
        for(int i=0;i<k;i++){
            int c=mult[label[f[i]]];qr[c].push_back(i);marks+=c>1;
        }
        for(int j=0;j<live;j++)qc[mult[label[p[j]]]].push_back(j);
        group_list.clear();
        for(int j=1;j<=n;j++){
            if(nat==k&&exact&&int(qr[j].size())!=target[j])throw logic_error("wrong quota");
            int m=min(qr[j].size(),qc[j].size());
            while(m-->0)group_list.push_back(j);
        }
        // A singleton sweep starts every round, also after rank repair.
        singles_pairs(false);
        obligatory+=k;
    }
    template<int D>inline void move_alloc(){
        if(group_list.empty()){
            // Some allocations forbid all composition-preserving exchanges.
            // Only independent full-support restarts give a fixed-code guarantee.
            return;
        }
        for(int t=0;t<steps;t++)for(int s=0;s<32;s++){
            int c=group_list[moves()%group_list.size()];
            int i=qr[c][moves()%qr[c].size()],j=qc[c][moves()%qc[c].size()];
            proposed++;
            if(!a[i].at(j))continue;
            if(check&&(mult[label[f[i]]]!=c||mult[label[p[j]]]!=c))throw logic_error("drift");
            pivot<D>(i,j);changes++;break;
        }
    }

    // A table record can use a direction in a complete information
    // block instead of an individual row. The total number of records,
    // hash widths, and group walk remain unchanged. Slots move only by
    // exchanging two complete blocks with the same weight enumerator.
    struct AtomSet{
        LocalStructure::ids rows{};
        int dim=0;
        vector<int> targets;
    };
    struct Atom{
        uint16_t pos[5]{};
        int count=0;
        array<U,8> selector{};
        void clear(){count=0;selector.fill(0);}
        void append(int i){
            if(count>=5)throw logic_error("unsupported direction");
            pos[count++]=i;selector[i>>6]^=U(1)<<(i&63);
        }
    };
    vector<vector<int>> dir;
    vector<AtomSet> collection;
    array<Atom,513> atoms{};
    int group_of[N]{};
    int record=0,scan_order=0;
    mt19937_64 atomrng;
    alignas(64) Bits expanded[513];
    long long atomic=0,discard=0,dircount=0,dirsum=0,dircost=0,arity[21]{};
    void init_atoms(){
        if(!record)return;
        if(record<1||record>5||signal<2)throw logic_error("direction method");
        atomrng=windows;atomrng.discard(1847);
        dir.resize(geo.parts.size());
        for(int i=0;i<int(dir.size());i++){
            auto &u=geo.parts[i];
            auto &q=dir[i];
            for(int j=1;j<1<<u.p;j++)q.push_back(j);
            shuffle(q.begin(),q.end(),atomrng);
            if(record!=5&&record!=1)stable_sort(q.begin(),q.end(),[&](int x,int y){return u.weights[x-1]<u.weights[y-1];});
            if(record==2){
                vector<int> good;LocalStructure::Basis b;
                for(int x:q)if(b.insert(x,x))good.push_back(x);
                if(int(good.size())!=u.p)throw logic_error("local directions incomplete");
                q.swap(good);
            }
        }
        expanded[k]=Bits{};atoms[k].clear();
    }
    void refresh(int group){
        auto &S=collection[group];
        int u=geo.component[label[f[S.rows[0]]]];
        auto &v=geo.parts[u];
        if(check){
            if(S.dim!=v.p||S.targets.size()>dir[u].size())throw logic_error("bad record count");
            for(int j=0;j<v.p;j++)if(geo.component[label[f[S.rows[j]]]]!=u)throw logic_error("changed slot");
        }
        for(int j=0;j<int(S.targets.size());j++){
            auto&x=atoms[S.targets[j]];x.clear();
            int state=dir[u][j];
            if(record==1){
                x.append(S.targets[j]);
                dircount++;dirsum++;
                continue;
            }else{
                for(int i=0;i<S.dim;i++)if(pop(geo.mask[label[f[S.rows[i]]]]&state)&1)x.append(S.rows[i]);
            }
            if(!x.count||!state)throw logic_error("zero record");
            dircount++;dirsum+=x.count;dircost+=v.weights[state-1];
        }
    }
    void build_atoms(){
        if(!record)return;
        collection.clear();fill(group_of,group_of+k,-1);
        for(int j=0;j<k;j++){atoms[j].clear();atoms[j].append(j);}
        vector<int> pool;
        vector<pair<int,int>> ordered;
        for(auto&bucket:buckets)for(auto&slot:bucket.from){
            int id=collection.size();
            collection.push_back({slot,bucket.p,{}});
            for(int j=0;j<bucket.p;j++){
                int t=slot[j];group_of[t]=id;
                if(record==4)pool.push_back(t);
                else collection.back().targets.push_back(t);
            }
            if(record==4){
                auto &v=geo.parts[geo.component[label[f[slot[0]]]]];
                for(int cost:v.weights)ordered.emplace_back(cost,id);
            }
        }
        if(record==4){
            shuffle(ordered.begin(),ordered.end(),atomrng);
            stable_sort(ordered.begin(),ordered.end(),[](auto a,auto b){return a.first<b.first;});
            shuffle(pool.begin(),pool.end(),atomrng);
            if(ordered.size()<pool.size())throw logic_error("too few records");
            for(int i=0;i<int(pool.size());i++)collection[ordered[i].second].targets.push_back(pool[i]);
        }
        for(int id=0;id<int(collection.size());id++)refresh(id);
    }
    template<int D>inline void materialize(){
        for(int j=0;j<k;j++){
            auto&v=atoms[j];auto &y=expanded[j];
            if(v.count==1)for(int b=0;b<D;b++)y.w[b]=a[v.pos[0]].w[b];
            else for(int b=0;b<D;b++){
                U x=a[v.pos[0]].w[b];
                for(int l=1;l<v.count;l++)x^=a[v.pos[l]].w[b];
                y.w[b]=x;
            }
        }
        if(check)for(int j=0;j<k;j++){
            Bits x;for(int u=0;u<atoms[j].count;u++)x.flip(f[atoms[j].pos[u]]);
            for(int t=0;t<r;t++)if(expanded[j].at(t))x.flip(p[t]);
            verify(x,atoms[j].count+expanded[j].wt());
        }
    }
    void atom_output(const Bits &v,const array<U,8>& Y,int d,int cost){
        int rec[20],z=0;
        for(int b=0;b<8;b++){
            U y=Y[b];while(y){
                if(z>=20)throw logic_error("too many touched rows");
                rec[z++]=64*b+__builtin_ctzll(y);y&=y-1;
            }
        }
        if(z!=d||d==0)throw logic_error("inconsistent information weight");
        output(v,d,rec,cost);
    }
    void atom_sweep(){
        for(int j=0;j<k;j++){
            auto &v=expanded[j];auto&x=atoms[j];
            int value=v.wt()+x.count;checks++;atomic++;
            if(value<best||value<=tie_limit)atom_output(v,x.selector,x.count,value);
        }
    }
    template<int D>inline void atom_check(int u,int v,int x,int y,int i,int j){
        array<U,8> Y{};int d=0;
        for(int b=0;b<(k+63)/64;b++){
            Y[b]=atoms[u].selector[b]^atoms[v].selector[b]^atoms[x].selector[b]^atoms[y].selector[b];
            d+=pop(Y[b]);
        }
        if(!d){discard++;return;}
        if(d>20)throw logic_error("large information weight");
        arity[d]++;int w=d;
        for(int b=0;b<D;b++)w+=pop(expanded[u].w[b]^expanded[v].w[b]^expanded[x].w[b]^expanded[y].w[b]);
        if(w<best||w<=tie_limit){
            Bits z=expanded[u];z.add(expanded[v]);z.add(expanded[x]);z.add(expanded[y]);
            atom_output(z,Y,d,w);
            cout<<"F nav "<<bases<<" "<<checks<<" "<<i<<" "<<j<<" "<<((queries+bin(i-L)+j-L+1)<<way)<<char(10);
        }
    }

    packscore::Filter scoremap;
    int basetau=0;
    array<long long,6> usages{};
    U infohash=0xEB13153F4ULL;
    mt19937_64 coins;
    void arrange_signature(vector<int>&direct,const vector<LocalStructure::Basis>&base){
        if(signal<2)return;
        vector<uint8_t> untouched(base.size(),1);
        for(int i=0;i<k;i++)untouched[geo.component[label[f[i]]]]=0;
        array<int,6> volume{};
        for(int i=0;i<int(base.size());i++)if(untouched[i])volume[geo.parts[i].p]+=geo.parts[i].p;
        int d=max_element(volume.begin()+1,volume.end())-volume.begin();
        int tail=volume[d];
        // A sufficiently long run of complete, equal-dimension blocks.
        if(d>1&&tail>=max(24,min(64,active0*2/5))&&active0>=width+24){
            vector<int> early,late;
            vector<uint8_t> added(base.size());
            for(int x:direct){
                int v=geo.component[x];
                if(untouched[v]&&geo.parts[v].p==d){
                    if(!added[v]){
                        for(int j=0;j<d;j++)late.push_back(base[v].positions[j]);
                        added[v]=1;
                    }
                }else early.push_back(x);
            }
            if(int(late.size())!=tail||early.size()+late.size()!=direct.size())throw logic_error("signal grouping");
            early.insert(early.end(),late.begin(),late.end());direct.swap(early);
            scoremap.assign(basetau,width,active0-tail,tail,d,signal==3);
        }else{
            int usable=active0>=width+24?active0:r;
            scoremap.assign(basetau,width,0,usable,1,false);
        }
        signalbits=scoremap.used;signalmask=scoremap.selected;
    }
    void check_signature(){
        if(signal<2||scoremap.step==1||!check)return;
        int end=scoremap.first+(scoremap.stops-1)*scoremap.step+scoremap.used;
        if(end>active0||scoremap.first<width)throw logic_error("window outside live slots");
        for(int j=scoremap.first;j<end;j+=scoremap.step){
            int v=geo.component[label[p[j]]];
            for(int q=0;q<scoremap.step;q++)if(geo.component[label[p[j+q]]]!=v)throw logic_error("lost grouping");
        }
    }
    template<int D,int K,int P>inline void dispatch_score(){
        auto t=signal>=2?scoremap.order:1;
        usages[t]++;
        if(t==1)stream<D,K,P,1>();
        else if(t==2)stream<D,K,P,2>();
        else if(t==3)stream<D,K,P,3>();
        else if(t==4)stream<D,K,P,4>();
        else stream<D,K,P,5>();
    }

    GeoBlocks geo;
    int locmode=0,walkmode=0,active0=0,signal=0,period0=2048,signalbits=64;
    bool analyzed=false;
    U signalmask=~U(0);
    vector<LocalStructure::Slot> buckets;
    vector<int> localwant,whole_groups,bit_groups;
    long long chunk_requested=0,chunk_ok=0,mixed_initial=0,whole_initial=0,marks_total=0,blocksum=0;
    double opt_tau=0.,gtarget=0.,gcost=0.;
    void inspect(const vector<Bits>&links,int depth){
        if(analyzed)return;
        if(!scheme)scheme=50;
        detect();
        vector<LocalStructure::col> gen(classes+1);
        for(int i=0;i<k;i++){
            gen[label[f[i]]][i>>6]|=1ULL<<(i&63);
            for(int j=0;j<r;j++)if(a[i].at(j))gen[label[p[j]]][i>>6]|=1ULL<<(i&63);
        }
        vector<vector<int>> E;
        if(depth>=5)for(auto&c:links)if(c.wt()<=6){
            int v[6],s=0;
            for(int j=0;j<n;j++)if(c.at(j)&&label[j]){
                int t=0;while(t<s&&v[t]!=label[j])t++;
                if(t==s)v[s++]=label[j];
                else v[t]=v[--s];
            }
            if(s>=5)E.emplace_back(v,v+s);
        }
        geo.construct(gen,mult,E,depth);
        if(geo.dims<k||geo.dims>classes)throw logic_error("group rank");
        active0=geo.dims-k;analyzed=true;
        cout<<"F blocks "<<geo.dims<<" "<<active0<<" "<<classes<<" "<<zeros<<" "<<geo.covered<<" "<<geo.triangle<<" "<<geo.quad<<" "<<geo.extra<<" "<<geo.skip<<" "<<geo.bad<<" "<<geo.nontrivial<<" "<<elapsed()<<char(10);
    }
    void configure_projective(){
        locmode=scheme%10;walkmode=scheme/10-2;
        if(walkmode<0||walkmode>4||!analyzed)throw logic_error("block policy");
        basetau=tau;coins=windows;coins.discard(781);
        if(signal>=2 && (walkmode<2||walkmode>3))throw logic_error("packed walk");
        rwidth=active0>=64+width?active0:r;
        if(signal==1&&active0<64+width&&active0>=width+8){
            rwidth=active0;signalbits=rwidth-width;
            signalmask=~U(0)>>(64-signalbits);
            tau=clamp(int(round(.5*signalbits-(32.-tau)*sqrt(signalbits/64.))),0,signalbits);
        }
        double tilt=locmode==9?.01*intensity:0.;
        geo.profile(mult,tilt);geo.allocation(k);init_atoms();
        cout<<"F opt "<<geo.real<<" "<<geo.forced<<" "<<geo.splits<<" "<<geo.dpvalue<<" "<<tilt<<" "<<signalbits<<char(10);
        int l=geo.kinds.size();
        buckets.resize(l);localwant.assign(l,0);
        mt19937_64 origin=setup_rng;
        setup_rng.seed(origin()^0x8097D1E251B7BEA9ULL);
        policy_rng.seed(origin()^0xE044A7BB34DA34C1ULL);
        vector<double> bits(l,0);
        if(geo.dims>k){
            mixlaw::Curve law(geo.kinds,k);
            // Same initialization overhead on matched controls.
            auto z=law.solve(locmode==5?.25*intensity:locmode==3||locmode==6?law.r:23.);
            opt_tau=law.E;
            if(locmode==4)z=law.first;
            gcost=z.D;gtarget=z.rate;
            if(locmode==6){
                double prop=min(1.,intensity/100.);
                for(int j=0;j<l;j++)z.b[j]=(1.-prop)*law.first.b[j]+prop*z.b[j];
            }
            for(int j=0;j<l;j++){
                auto&t=geo.kinds[j];
                if(locmode==7)z.b[j]=t.a*(1.-double(k)/geo.dims);
                bits[j]=min(t.a,max(0.,t.a-z.b[j]))*t.p;
            }
        }else for(int j=0;j<l;j++)bits[j]=geo.kinds[j].a*geo.kinds[j].p;
        if(locmode==9){
            fill(bits.begin(),bits.end(),0.);
            for(int i=0;i<int(geo.parts.size());i++)bits[geo.parts[i].type]+=geo.ranks[i];
        }
        // Round by minimizing absolute allocation error, then split count.
        // Ties may differ between equivalent types. Each allocation is
        // feasible on the ambient product before repair on the subcode.
        vector<double> prev(k+1,1.e90),next;
        vector<vector<int>> back;
        prev[0]=0.;
        for(int j=0;j<l;j++){
            auto&t=geo.kinds[j];buckets[j].p=t.p;
            next.assign(k+1,1.e90);back.emplace_back(k+1,-1);
            for(int u=0;u<=min(k,int(t.p*t.a));u++){
                double v=abs(bits[j]-u)+(u%t.p?1.e-6:0.);
                for(int q=0;q<=k-u;q++)if(prev[q]+v<next[u+q]-1.e-10){
                    next[u+q]=prev[q]+v;back.back()[u+q]=u;
                }
            }
            prev.swap(next);
        }
        int remaining=k;
        for(int j=l-1;j>=0;j--){
            int q=back[j][remaining];
            if(q<0||q>remaining)throw logic_error("allocation rounding");
            localwant[j]=q;remaining-=q;
        }
        if(remaining)throw logic_error("quota total");
        for(int j=0;j<l;j++){
            auto&t=geo.kinds[j];cout<<"F inner "<<t.p<<" "<<t.n<<" "<<geo.per[j].size()<<" "<<localwant[j]<<" "<<bits[j]<<char(10);
        }
    }
    void install_active(int q,int j){
        if(q==j)return;
        for(int i=0;i<k;i++)if(a[i].at(q)!=a[i].at(j)){a[i].flip(q);a[i].flip(j);}
        swap(p[q],p[j]);
    }
    template<int D>void arrange_blocks(){
        using Slot=LocalStructure::ids;
        vector<int> points;int N0=geo.parts.size();
        bool physical=locmode==0;
        for(int x=1;x<=classes;x++)for(int t=0;t<(physical?mult[x]:1);t++)points.push_back(x);
        shuffle(points.begin(),points.end(),setup_rng);
        if(locmode==8)stable_sort(points.begin(),points.end(),[&](int i,int j){return mult[i]>mult[j];});
        vector<LocalStructure::Basis> base(N0);
        vector<int> direct,request,backup;
        if(locmode==9){
            vector<int> quota=geo.ranks;
            vector<GeoBlocks::Set> flats(N0);
            for(auto&group:geo.per){
                vector<int> idx=group;
                shuffle(idx.begin(),idx.end(),policy_rng);
                for(size_t j=0;j<group.size();j++){
                    int i=idx[j],s=geo.ranks[group[j]];
                    quota[i]=s;auto&list=geo.parts[i].winners[s];
                    flats[i]=list[policy_rng()%list.size()];
                }
            }
            for(int pass=0;pass<2;pass++)for(int x:points){
                int v=geo.component[x];
                if(GeoBlocks::in(flats[v],geo.mask[x])!=(pass==0))continue;
                if(!base[v].insert(geo.mask[x],x))continue;
                direct.push_back(x);
                if(!pass)request.push_back(x);
                else backup.push_back(x);
            }
            if(int(request.size())!=k)throw logic_error("partial count");
            if(check){
                vector<int> cnt(N0);
                for(int x:request)cnt[geo.component[x]]++;
                if(quota!=cnt)throw logic_error("wrong partial quotas");
            }
            request.insert(request.end(),backup.begin(),backup.end());
        }else{
            for(int x:points)if(base[geo.component[x]].insert(geo.mask[x],x))direct.push_back(x);
            if(locmode==0||locmode==1||locmode==8)request=direct;
            else{
                vector<int> order(N0);iota(order.begin(),order.end(),0);
                shuffle(order.begin(),order.end(),policy_rng);
                vector<int> take=localwant;
                for(int v:order){
                    auto&u=geo.parts[v];
                    for(int j=0;j<u.p;j++){
                        int x=base[v].positions[j];
                        if(locmode==2)request.push_back(x);
                        else if(take[u.type]){request.push_back(x);--take[u.type];}
                        else backup.push_back(x);
                    }
                }
                if(locmode!=2){
                    if(int(request.size())!=k)throw logic_error("initial count mismatch");
                    shuffle(request.begin(),request.end(),policy_rng);
                    shuffle(backup.begin(),backup.end(),policy_rng);
                    request.insert(request.end(),backup.begin(),backup.end());
                }
            }
        }
        if(int(direct.size())!=geo.dims||request.size()!=direct.size())throw logic_error("basis extraction");
        vector<int> rows(classes+1,-1),cols(classes+1,-1),priority(k);
        for(int i=0;i<k;i++)rows[label[f[i]]]=i;
        for(int j=0;j<live;j++)cols[label[p[j]]]=j;
        iota(priority.begin(),priority.end(),0);
        shuffle(priority.begin(),priority.end(),setup_rng);
        int got=0,nat=0;
        for(int q=0;q<geo.dims&&got<k;q++){
            int g=request[q],i=rows[g];
            if(i<0){
                int j=cols[g];if(j<0)throw logic_error("absent representative");
                for(int v:priority)if(!fixedrow[v]&&a[v].at(j)){
                    int h=label[f[v]];
                    pivot<D>(v,j);
                    cols[h]=j;rows[h]=-1;cols[g]=-1;rows[g]=v;i=v;break;
                }
            }
            if(i>=0){
                if(fixedrow[i])throw logic_error("double request");
                fixedrow[i]=true;++got;nat+=q<k;
            }
        }
        if(got!=k)throw logic_error("rank repair");
        ++schedule_count;missed+=nat<k;overlap+=nat;
        fill(fixedrow,fixedrow+k,false);
        shuffle(direct.begin(),direct.end(),setup_rng);
        arrange_signature(direct,base);
        int off=0;
        for(int x:direct)if(cols[x]>=0){
            int q=cols[x];int h=label[p[off]];
            install_active(q,off);cols[h]=q;cols[x]=off;off++;
        }
        if(off!=active0)throw logic_error("active directions");
        for(auto&w:buckets)w.clear();
        vector<int> cnt(N0);
        for(int i=0;i<k;i++){
            int x=label[f[i]],u=geo.component[x];
            ++cnt[u];marks+=mult[x]>1;marks_total+=geo.parts[u].p>1;
            buckets[geo.parts[u].type].rows.push_back(i);
        }
        for(int j=0;j<active0;j++)buckets[geo.type(label[p[j]])].cols.push_back(j);
        for(int h=0;h<N0;h++){
            int d=geo.parts[h].p,t=geo.parts[h].type;
            if(cnt[h]!=0&&cnt[h]!=d){mixed_initial++;continue;}
            Slot S{};
            if(cnt[h]){
                for(int u=0;u<d;u++)S[u]=rows[base[h].positions[u]];
                buckets[t].from.push_back(S);whole_initial++;
            }else{
                for(int u=0;u<d;u++)S[u]=cols[base[h].positions[u]];
                buckets[t].to.push_back(S);
            }
            if(check)for(int u=0;u<d;u++)if(S[u]<0||S[u]>=(cnt[h]?k:active0))throw logic_error("bad local slot");
        }
        whole_groups.clear();bit_groups.clear();
        for(int t=0;t<int(buckets.size());t++){
            auto &w=buckets[t];
            if(nat==k&&((locmode>=3&&locmode<=7)||locmode==9)&&localwant[t]!=int(w.rows.size()))throw logic_error("wrong block count");
            int cap=min(w.from.size(),w.to.size())*w.p;
            for(int j=0;j<cap;j++)whole_groups.push_back(t);
            cap=min(w.rows.size(),w.cols.size());
            for(int j=0;j<cap;j++)bit_groups.push_back(t);
        }
        build_atoms();
        singles_pairs(false);obligatory+=k;
        if(check)validate_basis();
    }
    template<int D>inline void move_blocks(){
        if(!active0)return;
        int mode=walkmode;
        if(mode==3)mode=(whole_groups.empty()&&signal<2)?1:2;
        if(mode==4)mode=whole_groups.empty()?0:2;
        if((mode==2&&whole_groups.empty())||(mode==1&&bit_groups.empty()))return;
        for(int t=0;t<steps;){
            int cost=1;
            for(int tries=0;tries<32;tries++){
                proposed++;
                if(mode==2){
                    auto &o=buckets[whole_groups[moves()%whole_groups.size()]];
                    auto rows=o.from[moves()%o.from.size()];auto cols=o.to[moves()%o.to.size()];
                    int p0=o.p;chunk_requested++;
                    if(!LocalStructure::elimination<D>(a,rows,cols,p0))continue;
                    for(int i=0;i<p0;i++)pivot<D>(rows[i],cols[i]);
                    if(check)for(int i=0;i<p0;i++){
                        if(geo.component[label[f[rows[i]]]]!=geo.component[label[f[rows[0]]]]||
                           geo.component[label[p[cols[i]]]]!=geo.component[label[p[cols[0]]]])throw logic_error("broken exchange");
                    }
                    if(record)refresh(group_of[rows[0]]);
                    cost=p0;chunk_ok++;changes+=p0;break;
                }
                int i,j;
                if(mode){
                    auto &o=buckets[bit_groups[moves()%bit_groups.size()]];
                    i=o.rows[moves()%o.rows.size()];j=o.cols[moves()%o.cols.size()];
                    if(check&&geo.type(label[f[i]])!=geo.type(label[p[j]]))throw logic_error("type drift");
                }else{i=moves()%k;j=moves()%active0;}
                if(!a[i].at(j))continue;
                pivot<D>(i,j);changes++;break;
            }
            t+=cost;
        }
    }

    template<int D> void synchronize(){
        int seen[N+1]{};seen[0]=1;
        for(int i=0;i<k;i++){
            if(seen[label[f[i]]])throw logic_error("repeated information bit");
            seen[label[f[i]]]=1;
        }
        int j=0;
        for(int q=0;q<r;q++){
            int t=label[p[q]];if(seen[t])continue;
            seen[t]=1;
            if(q>j){
                for(int i=0;i<k;i++)if(a[i].at(q)!=a[i].at(j)){a[i].flip(q);a[i].flip(j);}
                swap(p[j],p[q]);
            }
            j++;
        }
        if(j!=live)throw logic_error("residual size mismatch");
        vector<int> list(k);iota(list.begin(),list.end(),0);
        shuffle(list.begin(),list.end(),setup_rng);
        nfixed=0;fill(fixedrow,fixedrow+k,false);
        int target=min(k-12,(min(k,heavy)*intensity+50)/100);
        if(scheme==2||scheme==4||scheme==5){
            vector<int> rows(classes+1,-1),cols(classes+1,-1),ranked;
            for(int i=0;i<k;i++)rows[label[f[i]]]=i;
            for(int i=0;i<live;i++)cols[label[p[i]]]=i;
            for(int g=1;g<=classes;g++)if(mult[g]>=2)ranked.push_back(g);
            shuffle(ranked.begin(),ranked.end(),setup_rng);
            if(scheme!=5)stable_sort(ranked.begin(),ranked.end(),[&](int i,int j){return mult[i]>mult[j];});
            for(int g:ranked){
                if(nfixed>=target)break;
                int t=rows[g];
                if(t<0){
                    int q=cols[g];
                    if(q<0)throw logic_error("missing representative");
                    for(int i:list)if(!fixedrow[i]&&a[i].at(q)){
                        int u=label[f[i]];pivot<D>(i,q);t=i;
                        rows[u]=-1;cols[u]=q;rows[g]=t;cols[g]=-1;
                        break;
                    }
                }
                if(t>=0){fixedrow[t]=true;nfixed++;}
            }
        }
        if(scheme==3){
            for(int i:list)if(nfixed<target){fixedrow[i]=true;nfixed++;}
        }
        if(scheme>=20)arrange_blocks<D>();else if(scheme>=8)arrange_quota<D>();
        int count=0;for(int i=0;i<k;i++)if(!fixedrow[i])mobile[count++]=i;
        if(count!=k-nfixed||count<1)throw logic_error("mobile size");
        iota(samplemap,samplemap+r,0);
        if(scheme==4||scheme==6){
            // Mix all residual positions only for sampling. Updating the basis
            // still uses the first 'live' positions through an external map.
            mt19937_64 randomizer=setup_rng;
            int init[N];iota(init,init+r,0);
            for(int q=r-1;q>0;q--){
                int y=randomizer()%(q+1);
                for(int i=0;i<k;i++)if(a[i].at(q)!=a[i].at(y)){a[i].flip(q);a[i].flip(y);}
                swap(p[q],p[y]);swap(init[q],init[y]);
            }
            for(int q=0;q<r;q++)samplemap[init[q]]=q;
        }
        if(check)validate_basis();
    }
    int samplemap[N]{};
    template<int D> inline void advance_bundle(){
        if(!scheme){advance_b<D>();return;}
        if(!bases||bases%restartEvery==0){
            if(bases)restart();
            synchronize<D>();
        }
        if(bases%restartEvery||!bases){
            if(scheme>=20)move_blocks<D>();else if(scheme>=8)move_alloc<D>();
            else if(scheme==7){
                for(int t=0;t<2*steps&&live;t++){
                    int i=moves()%k,j=samplemap[moves()%live];U coin=moves()>>1;proposed++;
                    if(!a[i].at(j))continue;
                    int loss=mult[label[f[i]]]-mult[label[p[j]]];
                    if(loss>0&&coin>=prob[loss])continue;
                    pivot<D>(i,j);changes++;
                }
            }else{
                for(int t=0;t<steps&&live;t++)for(int d=0;d<32;d++){
                    int i=mobile[moves()%(k-nfixed)],j=samplemap[moves()%live];proposed++;
                    if(!a[i].at(j))continue;
                    pivot<D>(i,j);changes++;break;
                }
            }
        }
        if(check){
            bool seen[N+1]{};seen[0]=true;
            for(int i=0;i<k+live;i++){
                int z=label[i<k?f[i]:p[samplemap[i-k]]];
                if(seen[z])throw logic_error("duplicate active column");
                seen[z]=true;
            }
        }
        if(!(bases&63)){
            for(int i=0;i<k;i++){int w=mult[label[f[i]]];excess+=w-1;over+=w>1;}
        }
        ++bases;
    }
    template<int D,int K> inline void sample_active(){
        U q=windows();
        int off=q%max(1,rwidth-width-signalbits+1);
        if(signal>=2){
            check_signature();
            off=scoremap.first+int(q%scoremap.stops)*scoremap.step-width;
            tau=scoremap.tail.pick(coins());
        }
        if(record){
            materialize<D>();
            if(scan_order)atom_sweep();
        }
        Bits *view=record?expanded:a;
        for(int i=0;i<k;i++){
            index[i]=view[i].slice(off)&mask;sig[i]=view[i].slice(off+width)&signalmask;
        }
        if(check){
            for(int i=0;i<k;i++){hash(path,f[i]);hash(infohash,f[i]);}
            validate_basis();
            for(int i=0;i<k;i++){
                hash(path,f[i]);for(int b=0;b<(r+63)/64;b++)hash(path,a[i].w[b]);
            }
            for(int j=0;j<r;j++)hash(path,p[j]);
        }
    }

    int pad=0;
    long long grades[5]{};
    // A selected half can reserve its final row for the identity of XOR.
    // The pair-loop lengths do not change. k denotes a zero row outside G.
    // The information weight of a surviving record is recovered exactly.
    template<int D> inline void joined(int addr,int i,int j){
        int z=ids[addr];if(!z)return;
        if(check){
            if(!(0<=(z&255)&&(z&255)<(z>>8)&&(z>>8)<L&&L<=j&&j<i&&i<k))throw logic_error("address");
            hash(trace,((U(i)<<32)|(U(j)<<16)|U(z))^U(bases));
        }
        int p0=rowid[z>>8],p1=rowid[z&255],p2=rowid[i],p3=rowid[j];
        const int d=4-int(p0==k)-int(p2==k);
        checks++;grades[d]++;
        if(record){atom_check<D>(p0,p1,p2,p3,i,j);return;}
        int w=d;
        for(int b=0;b<D;b++)w+=pop(a[p0].w[b]^a[p1].w[b]^a[p2].w[b]^a[p3].w[b]);
        if(w<best||w<=tie_limit){
            int selected[4],h=0;
            if(p0!=k)selected[h++]=p0;
            selected[h++]=p1;
            if(p2!=k)selected[h++]=p2;
            selected[h++]=p3;
            if(h!=d)throw logic_error("wrong information weight");
            Bits z=a[p0];z.add(a[p1]);z.add(a[p2]);z.add(a[p3]);
            output(z,d,selected,w);
            // The whole query is charged. Every supported group divides 400000000.
            cout<<"F nav "<<bases<<" "<<checks<<" "<<i<<" "<<j<<" "<<((queries+bin(i-L)+j-L+1)<<way)<<char(10);
        }
    }
    alignas(64) uint32_t offsets[16]{};
    void patterns(){
        int h=width-chunklog;
        if(h<0||scans>(1<<h))throw logic_error("not enough addresses");
        vector<int> t(1<<h);
        iota(t.begin(),t.end(),0);
        if(family==1)stable_sort(t.begin(),t.end(),[](int a,int b){return __builtin_popcount(a)<__builtin_popcount(b);});
        if(family==2){
            // A linear subspace with the same number of slots but spaced-out generators.
            for(auto&u:t){
                int y=0,d=0;
                for(int s=0;s<h;s++)if((s&1)==0)y|=((u>>d++)&1)<<s;
                for(int s=1;s<h;s+=2)y|=((u>>d++)&1)<<s;
                u=y;
            }
        }
        for(int i=0;i<scans;i++)offsets[i]=uint32_t(t[i])<<chunklog;
    }
    template<int D,int K,int P,int S>inline void stream(){
        static_assert(K*P<=64&&K*P>=8&&K>=4);
#if defined(__AVX512VPOPCNTDQ__) && !defined(SCALAR)
        const __m512i limit64=_mm512_set1_epi64(tau);
#endif
        unsigned center=~unsigned((family==0?K*P:K)-1);
        for(int i=L+1;i<k;i++){
            const U x=index[i],y=sig[i];
            for(int j=L;j<i;j++){
                const unsigned base=(x^index[j])&center;
                const U value=y^sig[j];
#if defined(__AVX512VPOPCNTDQ__) && !defined(SCALAR)
                __m512i rhs=_mm512_set1_epi64(value);
                U hits=0;
#pragma GCC unroll 16
                for(int b=0;b<K*P;b+=8){
                    unsigned start=base^offsets[b/K];
                    __m512i word;
                    if constexpr(K>=8)word=_mm512_load_si512(table+start+(b%K));
                    else{
                        __m256i a=_mm256_load_si256((const __m256i*)(table+start));
                        __m256i c=_mm256_load_si256((const __m256i*)(table+(base^offsets[b/K+1])));
                        word=_mm512_inserti64x4(_mm512_castsi256_si512(a),c,1);
                    }
                    __m512i pc=_mm512_popcnt_epi64(scoremap.lanes<S>(_mm512_xor_si512(rhs,word)));
                    hits|=U(_mm512_cmp_epu64_mask(pc,limit64,_MM_CMPINT_LE))<<b;
                }
                while(hits){
                    int t=__builtin_ctzll(hits);hits&=hits-1;
                    joined<D>((base^offsets[t/K])+(t%K),i,j);
                }
#else
                for(int b=0;b<P;b++){
                    unsigned start=base^offsets[b];
                    for(int t=0;t<K;t++)if(__builtin_expect(pop(scoremap.bits<S>(value^table[start+t]))<=tau,0))
                        joined<D>(start+t,i,j);
                }
#endif
            }
        }
    }
    template<int D,int K,int P>void search(){
        while((elapsed()<end_time||bases<base_goal||quick<fast_goal||checks<full_goal)
                 &&bases<budget_bases&&best>1){
            advance_bundle<D>();sample_active<D,K>();
            if(pad&1)index[L-1]=sig[L-1]=0;
            if(pad&2)index[k-1]=sig[k-1]=0;
            if(fifo)fill_list<K,false,true>();else fill_list<K,false,false>();
            if(check)for(int i=0;i<B;i++)valid+=bool(ids[i]);
            dispatch_score<D,K,P>();
            inserts+=bin(L);queries+=bin(k-L);quick+=1LL*K*P*bin(k-L);
        }
    }
    template<int D>void dispatch(){
        if(chunklog==way){
            if(way==3)search<D,8,1>();
            else if(way==4)search<D,16,1>();
            else if(way==5)search<D,32,1>();
            else if(way==6)search<D,64,1>();
            else throw logic_error("single group size");
        }
        else if(chunklog==2&&way==4)search<D,4,4>();
        else if(chunklog==2&&way==5)search<D,4,8>();
        else if(chunklog==2&&way==6)search<D,4,16>();
        else if(chunklog==3&&way==5)search<D,8,4>();
        else if(chunklog==3&&way==6)search<D,8,8>();
        else if(chunklog==4&&way==6)search<D,16,4>();
        else throw logic_error("width combination");
    }
    void start_search(string desc){
        auto start=desc.find('@');
        if(start!=string::npos){
            string q=desc.substr(start+1);desc.resize(start);
            replace(q.begin(),q.end(),'.',' ');
            istringstream opt(q);
            opt>>period0;
            if(!opt)throw logic_error("block restart period");
            if(opt>>signal){
                if(signal<0||signal>3)throw logic_error("signal policy");
                if(opt>>record){
                    if(opt>>scan_order){
                        if(scan_order<0||scan_order>1||(!record&&scan_order))throw logic_error("direction sweep");
                    }
                }
            }
        }
        replace(desc.begin(),desc.end(),'-',' ');
        istringstream opt(desc);string nm;
        opt>>nm>>scheme>>intensity>>pad>>family>>way>>chunklog>>tau>>fifo>>keep>>ratio>>split>>steps;
        if(!opt||nm!="m"||scheme<20||scheme>69||intensity<0||intensity>800||pad<0||pad>3||k<12||k>512||r<80||r>1024||family<0||family>2||way<3||way>6||
           chunklog<2||chunklog>way||way-chunklog>4||tau<1||tau>32||
           (unsigned)fifo>1||(unsigned)keep>1||ratio<10||ratio>800||steps<1||steps>512||split<15||split>85)
            throw logic_error("bad search settings");
        sample=1;softbits=actual=64;
        width=clamp(int(round(log2(max(1,bin(min(256,k*split/100)))*ratio/100.))),6,16);
        choose(way);scans=1<<(way-chunklog);
        if(L<2||k-L<2)throw runtime_error("halves too small");
        a[k]=Bits{};
        if(pad&1)rowid[L-1]=k;
        if(pad&2)rowid[k-1]=k;
        patterns();singles_pairs();if(!analyzed)inspect({},4);configure_projective();
        end_time=limit;
        if(getenv("FLOOR_WORK")&&budget_bases==numeric_limits<long long>::max()){
            const long long chunk=64LL*bin(k-k/2);
            fast_goal=100000000;
            base_goal=4*((fast_goal+chunk-1)/chunk);
            full_goal=checks+25000;limit+=100.;
        }
        restartEvery=period0;
        if(getenv("MIX_EVERY"))restartEvery=stoi(getenv("MIX_EVERY"));
        if(restartEvery<1)throw logic_error("restart period");
        memset(table,0,sizeof(table));memset(ids,0,sizeof(ids));
        if(r<=128)dispatch<2>();else if(r<=256)dispatch<4>();else if(r<=512)dispatch<8>();else dispatch<16>();
        if((bases<base_goal||quick<fast_goal||checks<full_goal)&&best>1)
            throw logic_error("work incomplete");
        if(checks!=atomic+obligatory+1LL*k*(k+1)/2+grades[2]+grades[3]+grades[4])throw logic_error("support counts");
        if((pad<3&&grades[2])||(!pad&&grades[3]))throw logic_error("unexpected grade");
        stats();
        cout<<"F dirs "<<record<<" "<<scan_order<<" "<<atomic<<" "<<discard<<" "<<dircount<<" "<<dirsum<<" "<<dircost;
        for(int j=1;j<=20;j++)cout<<" "<<arity[j];
        cout<<char(10);
        cout<<"F packed "<<signal<<" "<<basetau<<" "<<infohash;
        for(auto t:usages)cout<<" "<<t;
        cout<<char(10);
        cout<<"F geo "<<geo.dims<<" "<<active0<<" "<<geo.parts.size()<<" "<<geo.nontrivial<<" "<<geo.bad<<" "<<mixed_initial<<" "<<whole_initial<<" "<<marks_total<<" "<<chunk_requested<<" "<<chunk_ok<<" "<<opt_tau<<" "<<gtarget<<" "<<gcost<<char(10);
        cout<<"F laws "<<lambda<<" "<<ratio_quota<<" "<<mean_word<<" "<<schedule_count<<" "<<missed<<" "<<overlap<<" "<<obligatory<<" "<<marks<<" "<<restartEvery<<char(10);
        cout<<"F label "<<scheme<<" "<<intensity<<" "<<classes<<" "<<heavy<<" "<<zeros<<" "<<live<<" "<<rwidth<<" "<<nfixed
            <<" "<<changes<<" "<<proposed<<" "<<excess<<" "<<over<<char(10);
        cout<<"F grade "<<pad<<" "<<grades[2]<<" "<<grades[3]<<" "<<grades[4]<<char(10);
        cout<<"F goals "<<base_goal<<" "<<fast_goal<<" "<<full_goal<<" "<<end_time<<char(10);
        cout<<"F m "<<path<<" "<<trace<<" "<<valid<<" "<<tau<<" "<<B<<" "<<L<<" "<<signalbits<<char(10);
        cout<<"F addr "<<width-chunklog<<" "<<scans;
        for(int j=0;j<scans;j++)cout<<" "<<(offsets[j]>>chunklog);
        cout<<char(10);
    }
};

struct Recipe{
    int flags=31,depth=20,small=10,need=70;
    string dense,walk,local,smallblock;
    int cutoff=3,order=6,prefer=0;
    explicit Recipe(string arg){
        replace(arg.begin(),arg.end(),'/',' ');
        istringstream in(arg);string q,extra;
        if(!(in>>q>>flags>>depth>>small>>need>>dense>>walk>>local)||(in>>extra)||q!="q"||
            flags<0||flags>=20480||depth<0||depth>200||small<2||small>16||need<0||need>100)
            throw runtime_error("invalid policy");
        auto pos=local.find('|');
        if(pos!=string::npos){
            string v=local.substr(pos+1);local.resize(pos);
            replace(v.begin(),v.end(),'|',' ');
            istringstream d(v);
            d>>smallblock>>cutoff>>order>>prefer;
            if(!d||order<2||order>6||cutoff<0||cutoff>100||prefer<0||prefer>6)
                throw runtime_error("bad local block rule");
        }
    }
};
struct Combined:Unified{
    using Unified::Unified;
    // 1 split direct sums, 2 seek a full regular presentation, 4 recover
    // short checks, 8 use reliability ordering at low degree, 16 admit
    // a partial row space as a guide, 32 use an independent guide,
    // 64 use only checks of weight at most the median plus two,
    // 128 ignore a sparse presentation (negative control).
    static bool begins(const string& z,const char *prefix){return z.rfind(prefix,0)==0;}
    template<class P>unique_ptr<P> project()const{
        auto q=make_unique<P>(static_cast<const Code&>(*this),nullptr);
        q->budget_bases=budget_bases;
        return q;
    }
    void tiny(){
        for(int i=1;i<(1<<k)&&best>1;i++){
            // Reconstruct from Gray coefficients. The check part lives in
            // packed order, so only use the generator-coordinate selector.
            int y=i^(i>>1),d=pop(unsigned(y));Bits q;
            int idx[24],cnt=0;
            while(y){int j=__builtin_ctz(y);idx[cnt++]=j;q.add(a[j]);y&=y-1;}
            ++checks;
            if(d+q.wt()<best)output(q,d,idx,d+q.wt());
            if(!(i&511)&&timeup())break;
        }
        ++bases;stats();
    }
    void plain(U seed){
        if(k<=20){tiny();return;}
        if(r<64){singles_pairs();while(!timeup()&&best>1&&bases<budget_bases){next(4);singles_pairs();}stats();return;}
        go(Settings("u-1-5-50-0-4-0-128-1-0-0"),seed);stats();
    }
    void process(const Recipe& plan,U seed){
        string strategy="fallback";int nchecks=0,localrank=0,covered=0,passes=0;
        double degree=0.;int via=0;
        auto tag=[&](){
            cout<<"F route "<<strategy<<" "<<n<<" "<<k<<" "<<r<<" "<<sparse<<" "<<restore<<" "<<recognition
                <<" "<<passes<<" "<<nchecks<<" "<<localrank<<" "<<covered<<" "<<degree<<" "<<via<<" "<<elapsed()<<char(10);
        };
        if(k<=20||r<80||timeup()){tag();plain(seed);return;}
        h.erase(remove_if(h.begin(),h.end(),[](auto&v){return !v.wt();}),h.end());
        bias=1;
        if(!(plan.flags&128)){
            sparse=density();
            if(!sparse&&(plan.flags&2)){
                Settings opt("u-1-5-50-0-4-0-128-1-1-0");
                classify(opt,seed);
            }
        }
        vector<Bits> guide;
        Relations rel;
        if(sparse){
            via=restore?2:1;
            for(auto&v:h)degree+=v.wt();
            degree/=n;
        }else if((plan.flags&4)&&plan.depth&&r<=768){
            rel.high=plan.flags>>8;
            rel.expiry=now()+max(.002,(limit-elapsed())*.30);
            rel.discover(h,n,r,plan.small,plan.depth,seed^518218761ULL);
            cout<<"F extra "<<rel.high<<" "<<rel.extended<<" "<<rel.probes<<" "<<rel.visited<<" "<<rel.truncated<<" "<<rel.joined<<char(10);
            cout<<"F recover "<<rel.pre_rank<<" "<<rel.pre_count<<" "<<rel.final_rank<<" "<<rel.projection_passes<<" "<<rel.done<<" "<<rel.projected<<" "<<rel.examined0<<" "<<rel.hits0<<char(10);
            passes=rel.passes;nchecks=rel.detected.size();localrank=rel.row.size();
            if(localrank){
                Bits union0;
                for(auto&x:rel.row)for(int j=0;j<(n+63)/64;j++)union0.w[j]|=x.w[j];
                covered=union0.wt();
            }
            if(localrank*100>=plan.need*r&&covered*100>=85*n&&((plan.flags&16)||localrank==r)){
                int degree_sum=0,deg[N]{},cutoff=plan.small;
                const auto&v=(plan.flags&32)?rel.row:rel.detected;
                if((plan.flags&64)&&!v.empty())cutoff=min(cutoff,v[v.size()/2].wt()+2);
                for(auto&x:v){
                    int w=x.wt();if(w<2||w>cutoff)continue;
                    bool allowed=true;
                    for(int i=0;i<n;i++)if(x.at(i)&&deg[i]>=32){allowed=false;break;}
                    if(!allowed)continue;
                    guide.push_back(x);degree_sum+=w;
                    for(int i=0;i<n;i++)deg[i]+=x.at(i);
                    if(guide.size()==2048)break;
                }
                degree=double(degree_sum)/n;
                if(degree>=1.55&&degree<=16.0){
                    RowSpan fresh(n);int fullrank=0;
                    for(auto&x:guide)fullrank+=fresh.insert(x);
                    if(fullrank>r)throw logic_error("inconsistent row space");
                    if(fullrank==r||((plan.flags&16)&&100*fullrank>=plan.need*r)){
                        sparse=true;via=(fullrank==r?3:4);
                        if(check){
                            auto aug=h;aug.insert(aug.end(),guide.begin(),guide.end());
                            if(Reveal::eliminate(aug,n,nullptr)!=r)throw logic_error("bad short checks");
                        }
                    }
                }
                if(!sparse)guide.clear();
            }
        }
        if(timeup()){tag();singles_pairs();stats();return;}
        if(!plan.smallblock.empty()&&k<=512&&k>=22){
            auto q=project<Bundle>();
            q->inspect(rel.detected,plan.order);
            int expansion=q->geo.real-q->geo.dims;
            bool apply=expansion>0&&expansion*100>=plan.cutoff*q->geo.real;
            if(plan.prefer==1&&sparse)apply=false;
            if(plan.prefer==2&&via==1)apply=false;
            if(plan.prefer==3&&q->geo.bad>n/10)apply=false;
            if(plan.prefer==4&&q->active0<80)apply=false;
            if(plan.prefer==5)apply=true;
            if(plan.prefer==6){
                if(via==1||via==2||via==3||20*localrank>23*expansion)apply=false;
                if(q->geo.bad>n/10||q->active0<24)apply=false;
            }
            if(apply){
                strategy=plan.smallblock;tag();q->start_search(strategy);return;
            }
        }
        if(sparse&&plan.walk!="none"){
            const auto& checks0=guide.empty()?h:guide;
            bool impulse=(plan.flags&8)&&degree<=3.25&&
                none_of(checks0.begin(),checks0.end(),[](auto&row){return row.wt()<2;});
            if(impulse||begins(plan.walk,"i-")){
                strategy=impulse?"i-4-10-0-0":plan.walk;tag();
                auto q=project<Impulse>();q->execute(strategy,move(guide));return;
            }
            strategy=plan.walk;tag();
            auto q=project<EqualWalk>();q->budget_bases=budget_bases==numeric_limits<long long>::max()?0:budget_bases;
            q->wall_target=q->budget_bases?0.:limit;
            q->runenergy(strategy,seed,move(guide));return;
        }
        if(k<=512&&r<=512){
            if(!sparse&&localrank&&plan.local!="none"&&plan.local!="skip"){
                strategy=plan.local;
                if(begins(strategy,"c-")||begins(strategy,"pc-")){
                    if(k<=350){
                        tag();auto q=project<Catalog>();q->rel=move(rel);
                        opposite::Protect hedge;hedge.view=1;hedge.mode=3;
                        bool use=strategy.front()=='p';
                        q->run_c(strategy.substr(use?1:0),seed,use?&hedge:nullptr);return;
                    }
                    strategy="e-1-3-64-4-256-16-t-1-10-20-100-50-3-0-5-5-19-1-1-100-50-4";
                }
                tag();auto q=project<Locks>();q->rel=move(rel);
                q->execute_l(strategy,seed);return;
            }
            strategy=plan.dense;
            if(begins(strategy,"b-")){tag();project<Blend>()->start_search(strategy);return;}
            if(begins(strategy,"j-")){tag();project<Tiles>()->run_t(strategy);return;}
            if(begins(strategy,"y-")){tag();project<Mirror>()->run_m(strategy);return;}
            if(strategy!="plain")throw logic_error("dense rule");
        }
        if(begins(plan.dense,"b-")||begins(plan.dense,"j-")||begins(plan.dense,"y-")){
            strategy=begins(plan.dense,"b-")?plan.dense:"b-3-0-5-5-19-1-1-100-50-4";
            tag();project<Blend>()->start_search(strategy);return;
        }
        strategy="fallback";tag();plain(seed);
    }
    void run(const Recipe& plan,U seed){
        auto parts=(plan.flags&1)?blocks():vector<vector<int>>{};
        if(parts.size()<=1){process(plan,seed);return;}
        const double first=elapsed(),slice=(limit-first)/parts.size();
        // Direct products have distance equal to the smallest component distance.
        // Verify each strict improvement against the original check matrix.
        for(size_t j=0;j<parts.size()&&!timeup()&&best>1;j++){
            auto&part=parts[j];
            U child_seed=seed+0x9e3779b97f4a7c15ULL*(j+1);
            auto v=project<Combined>();v->limit=(j+1==parts.size()?limit:first+slice*(j+1));
            v->moves.seed(child_seed);v->windows.seed(0x5168d91276ULL^child_seed);
            // The common parent carries sums over previously processed parts.
            // Each isolated child starts its own work ledger at zero.
            v->bases=v->swaps=v->checks=v->inserts=v->queries=v->quick=v->seen=0;
            v->count1=v->count2=v->count4=0;
            v->restrict_to(part,h);
            ostringstream buf;buf<<setprecision(12);
            auto old=cout.rdbuf(buf.rdbuf());
            try{v->process(plan,child_seed);}catch(...){cout.rdbuf(old);throw;}
            cout.rdbuf(old);
            string line;istringstream input(buf.str());
            while(getline(input,line)){
                if(line.rfind("F route ",0)==0){cout<<line<<char(10);continue;}
                if(line.rfind("S ",0)==0){
                    istringstream s(line);char key;long long a1,a2,a3,a4,a5,a6,a7;
                    if(!(s>>key>>a1>>a2>>a3>>a4>>a5>>a6>>a7))throw logic_error("missing work");
                    bases+=a1;swaps+=a2;checks+=a3;inserts+=a4;queries+=a5;quick+=a6;seen+=a7;continue;
                }
                if(line.size()<3||line[0]!='W')continue;
                istringstream z(line);char key;double t;int w;
                z>>key>>t>>w;if(w>=best)continue;
                Bits x;
                for(int l=0;l<w;l++){int i;z>>i;x.flip(part.at(i-1));}
                verify(x,w);best=w;
                cout<<"W "<<t<<" "<<w;
                for(int t=0;t<n;t++)if(x.at(t))cout<<" "<<t+1;
                cout<<"\n";
            }
        }
        cout<<"F parts "<<parts.size()<<char(10);stats();
    }
};
int main(int argc,char**argv){
    try{
        if(argc<5)throw runtime_error("suite H policy seed seconds [origin] [rounds]");
        double origin=argc>=6&&stod(argv[5])!=0?stod(argv[5]):now();U seed=stoull(argv[3]);double limit=stod(argv[4]);
        if(!isfinite(limit)||limit<=0.)throw runtime_error("invalid time");
        cout<<setprecision(12);
        string arg=argv[2];
        auto s=make_unique<Combined>(argv[1],seed,origin,limit);
        if(argc>=7&&stoll(argv[6])>0)s->budget_bases=stoll(argv[6]);
        if(arg.rfind("u-",0)==0)s->search(argv[1],Settings(arg),seed);
        else if(arg.rfind("m-",0)==0)s->project<Bundle>()->start_search(arg);
        else s->run(Recipe(arg),seed);
    }catch(const exception&e){cerr<<e.what()<<endl;return 2;}return 0;
}

