// Dense-only local31, derived from geosearch.cpp by generate.py.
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
constexpr int N=4096, WORDS=N/64;
struct Bits{
    U w[WORDS]{};
    bool at(int i)const{return (w[i>>6]>>(i&63))&1;}
    void flip(int i){w[i>>6]^=U(1)<<(i&63);}
    int wt()const{int s=0;for(U u:w)s+=pop(u);return s;}
    U slice(int i)const{
        int b=i>>6,s=i&63;
        return s?((w[b]>>s)|(w[(b+1)&(WORDS-1)]<<(64-s))):w[b];
    }
    void add(const Bits& y){for(int i=0;i<WORDS;i++)w[i]^=y.w[i];}
    bool odd(const Bits& y)const{U s=0;for(int i=0;i<WORDS;i++)s^=w[i]&y.w[i];return pop(s)&1;}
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
#if defined(__AVX512VPOPCNTDQ__) || defined(__BMI2__)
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
        int left=clamp(k*split/100,0,min(left_cap()-(ext?C:0),k));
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

    // Preserve the original 256 limit up to 1024. For longer matrices
    // the two sides are balanced and the stored pair has two 16-bit indices.
    int left_cap() const {return n<=1024 ? 256 : k/2;}
    int ratio=100,way=0,restartEvery=2048,softbits=64,actual=64;
    alignas(64) uint32_t ids[TableSize]{},curs[TableSize]{},index[N]{};
    template<int D> inline void advance_b(){
        if(bases && bases%restartEvery==0) restart();
        else for(int t=0;t<steps;t++) exchange<D>();
        ++bases;
    }
};
struct Matched:Solver{
    using Solver::Solver;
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
            else memset(ids,0,B*sizeof(uint32_t));
        }
        if constexpr(Queue)memset(curs,0,(B/G)*sizeof(uint32_t));
        for(int i=1;i<L;i++){
            const U x=index[i],y=sig[i];
            for(int j=0;j<i;j++){
                int slot=x^index[j];
                if constexpr(Queue){
                    const int group=slot/G;
                    slot=group*G+(curs[group]++&(G-1));
                }
                const int id=(i<<16)|j;
                static_assert(!Pack);
                table[slot]=y^sig[j];ids[slot]=id;
            }
        }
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
            if(!(0<=(z&65535)&&(z&65535)<(z>>16)&&(z>>16)<L&&L<=j&&j<i&&i<k))throw logic_error("address");
            hash(trace,((U(i)<<32)|(U(j)<<16)|U(z))^U(bases));
        }
        int p0=rowid[z>>16],p1=rowid[z&65535],p2=rowid[i],p3=rowid[j];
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
        if(way!=5||chunklog!=5)throw logic_error("unexpected Blend configuration");
        search<D,32,1>();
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
        width=clamp(int(round(log2(max(1,bin(min(left_cap(),k*split/100)))*ratio/100.))),6,16);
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
        if(r<=128)dispatch<2>();
        else if(r<=256)dispatch<4>();
        else if(r<=512)dispatch<8>();
        else if(r<=1024)dispatch<16>();
        else if(r<=1536)dispatch<24>();
        else if(r<=2048)dispatch<32>();
        else if(r<=3072)dispatch<48>();
        else dispatch<64>();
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
struct Mirror: Blend{
    using Blend::Blend;
    int dims=0,use=0,margin=0,minimum=0;
    int anti=0,scorebits=0,low=0,high=0,cut[65]{},red[65]{};
    long long tiers[3]{},covered=0,hit[4]{},hist[7]{},highcalls=0;
    struct Collect{
        int pos[WORDS]{},shift[WORDS]{};U mask[WORDS]{};int count=0,take=0;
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
};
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
        const int p0=rowid[id>>16],p1=rowid[id&65535],p2=rowid[i],p3=rowid[j];
        const int cnt=4-int(p0==k)-int(p2==k),d=cnt+pop(ab);
        grade[d]++;switched[d-cnt]++;checks++;
        if(check){
            if(!(first<=(id&65535)&&(id&65535)<(id>>16)&&(id>>16)<L&&second<=j&&j<i&&i<k&&ab<(1<<fold)))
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
    template<int D,int J,int K,int P>void loop(){
        while((elapsed()<end_time||bases<base_goal||quick<fast_goal||checks<full_goal)
                &&bases<budget_bases&&best>1){
            advance_b<D>();observe_sections<D,J>();
            memset(ids,0,B*sizeof(uint32_t));memset(curs,0,(B/K)*sizeof(uint32_t));
            for(int i=first+1;i<L;i++)for(int j=first;j<i;j++){
                unsigned a0=(index[i]^index[j])/K,slot=a0*K+(curs[a0]++&(K-1));
                table[slot]=sig[i]^sig[j];ids[slot]=(i<<16)|j;
            }
            if(check)for(int j=0;j<B;j++)valid+=bool(ids[j]);
            pass<D,J,K,P>();
            inserts+=bin(L-first);queries+=bin(k-second);quick+=1LL*K*P*bin(k-second);
        }
    }
    template<int D>void dispatch_t(){
        if(way!=4||chunklog!=4||dims!=2||use!=1)throw logic_error("unexpected Tiles configuration");
        loop<D,2,16,1>();
    }
    void run_t(string desc){
        replace(desc.begin(),desc.end(),'-',' ');
        istringstream opt(desc);string nm;
        opt>>nm>>dims>>use>>margin>>minimum>>pad>>family>>way>>chunklog>>tau>>fifo>>keep>>ratio>>split>>steps;
        if(!opt||nm!="j"||dims<0||dims>4||use<0||use>4||margin<0||margin>6||minimum<32||minimum>64||
           pad!=3||k<12||k>=N||r<80||r>=N||family<0||family>1||way<3||way>6||
           chunklog<3||chunklog>way||(chunklog!=way&&family!=1)||tau<13||tau>25||fifo!=1||
           keep||ratio<10||ratio>800||steps<1||steps>512||split<15||split>85)
            throw logic_error("bad subspace settings");
        sample=1;softbits=actual=64;
        width=clamp(int(round(log2(max(1,bin(min(left_cap(),k*split/100)))*ratio/100.))),6,16);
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
        if(r<=128)dispatch_t<2>();
        else if(r<=256)dispatch_t<4>();
        else if(r<=512)dispatch_t<8>();
        else if(r<=1024)dispatch_t<16>();
        else if(r<=1536)dispatch_t<24>();
        else if(r<=2048)dispatch_t<32>();
        else if(r<=3072)dispatch_t<48>();
        else dispatch_t<64>();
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

// The benchmark input is dense by construction. The general-purpose sparse,
// direct-sum and local-check recognizers are not part of this specialization.
int main(int argc,char**argv){
  try{
    if(argc<5||argc>7)throw runtime_error("H local31-dense seed seconds [origin] [passes]");
    const double origin=argc>5 && stod(argv[5])!=0?stod(argv[5]):now();
    const U seed=stoull(argv[3]);const double duration=stod(argv[4]);
    if(!isfinite(duration)||duration<=0||string(argv[2])!="local31-dense")throw runtime_error("invalid mode");
    auto x=make_unique<Tiles>(argv[1],seed,origin,duration);
    if(argc==7){
        x->budget_bases=stoll(argv[6]);
        if(x->budget_bases<1)throw runtime_error("invalid pass count");
    }
    const bool use_tiles=x->n<=1024 ? (x->k<=512 && x->r<=512) : (x->k==x->r);
    const string mode=use_tiles?"j-2-1-2-48-3-0-4-4-19-1-0-100-50-4":"b-3-0-5-5-19-1-1-100-50-4";
    cout<<setprecision(12)<<"F route "<<mode<<" "<<x->n<<" "<<x->k<<" "<<x->r<<endl;
    if(use_tiles)x->run_t(mode);else x->start_search(mode);
    if(x->best>x->n||!x->bases)throw runtime_error("no complete pass");
    if(argc==7&&x->bases!=x->budget_bases)throw runtime_error("incomplete check");
  }catch(const exception&e){cerr<<e.what()<<endl;return 2;}
}
