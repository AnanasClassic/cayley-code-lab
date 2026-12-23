#include <sstream>
#include <memory>

// main.cpp

// fast.hpp

// model.hpp

// engine.hpp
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
constexpr int N=8192, WORDS=N/64;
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
    int n=0,r=0,k=0,best=0;
    vector<Bits> h;
    Bits a[N]; // A indexed by free column, systematic coordinates
    int f[N]{},p[N]{};
    mt19937_64 moves,windows;
    double start,limit;
    long long bases=0,swaps=0,checks=0,queries=0,inserts=0,quick=0,seen=0;
    string phase="search";
    int count1=0,count2=0,count4=0;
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
        if(w>=best)return;
        Bits x;
        for(int i=0;i<d;i++)x.flip(f[ix[i]]);
        for(int j=0;j<r;j++)if(z.at(j))x.flip(p[j]);
        verify(x,w);
        double t=elapsed();if(t>=limit)return;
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
        if(w<best)output(z,D,ix,w);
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
                for(int l=0;l<WORDS;l++)a[b].w[l]^=t.w[l]&mask;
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


// Small two-layer policy. Teacher probabilities computed over actions of one state.
template<int D,int H=16>
struct Policy{
    static constexpr int P=H*(D+2);
    using Vec=array<float,D>;
    array<float,P> x{},m{},v{},g{};
    int step=0;
    Policy(U seed){
        mt19937_64 gen(seed);normal_distribution<float> z;
        for(int i=0;i<H;i++){
            for(int j=0;j<D;j++)x[i*(D+2)+j]=z(gen)*sqrt(1.0/D);
            x[i*(D+2)+D]=z(gen)*0.1;
            x[i*(D+2)+D+1]=z(gen)*sqrt(1.0/H);
        }
    }
    inline float forward(const Vec& a,float* y=nullptr)const{
        float s=0;
        for(int i=0;i<H;i++){
            const float* t=x.data()+i*(D+2);
            float h=t[D];for(int j=0;j<D;j++)h+=t[j]*a[j];
            float b=h>=0?h:h*.05f;
            if(y)y[i]=b;
            s+=t[D+1]*b;
        }return s;
    }
    void back(const Vec& a,const float* y,float e){
        for(int i=0;i<H;i++){
            int b=i*(D+2);float u=e*x[b+D+1]*(y[i]>=0?1.f:.05f);
            g[b+D+1]+=e*y[i];g[b+D]+=u;
            for(int j=0;j<D;j++)g[b+j]+=u*a[j];
        }
    }
    void update(float lr=.008f){
        step++; float rate=lr*sqrt(1.-pow(.999,step))/(1.-pow(.9,step));
        for(int i=0;i<P;i++){
            m[i]=.9f*m[i]+.1f*g[i]; v[i]=.999f*v[i]+.001f*g[i]*g[i];
            x[i]-=rate*m[i]/(sqrt(v[i])+1.e-7f);g[i]=0;
        }
    }
    template<int K> void group(const Vec* a,const int* w,float temperature){
        float pred[K],y[K][H],q[K];
        for(int i=0;i<K;i++)pred[i]=forward(a[i],y[i]);
        float maxp=*max_element(pred,pred+K),z=0,norm=0;
        int best=*min_element(w,w+K);
        for(int i=0;i<K;i++){
            z+=(pred[i]=expf(pred[i]-maxp));
            norm+=(q[i]=expf(float(best-w[i])/temperature));
        }
        for(int i=0;i<K;i++)back(a[i],y[i],pred[i]/z-q[i]/norm);
    }
    void dump(const char* label)const{
        cout<<"M "<<label<<" "<<D<<" "<<H<<" "<<step;for(float z:x)cout<<" "<<z;cout<<"\n";
    }
};


struct Direct : Code{
    using Code::Code;
    enum Gate{HASH,SIEVE,NET,RAND,CHAIN,LOG};
    alignas(64) U slot[65536],sig[N];
    int ids[65536];
    unsigned char accept[25][25]{};
    mt19937_64 null_rng{0};unsigned tickets[N];
    using Net=Policy<5,12>;
    static Net::Vec feature(int u,int v){
        float a=(u-12)*.4f,b=(v-12)*.4f;
        return {a,b,min(a,b),max(a,b),float(abs(a-b))};
    }
    static int idx(U z){return int(z&65535);}
    static int sub1(U z){return pop((z>>16)&0xffffff);}
    static int sub2(U z){return pop(z>>40);}
    static double mass(int t){
        double r=1./(1<<24);for(int i=0;i<t;i++)r*=double(24-i)/(i+1);return r;
    }
    template<Gate gate,typename Ob>
    void sweep(int width,int tau,Ob observe,int shift){
        int l=k/2,buckets=1<<width,mask=buckets-1;
        int offset=windows()%max(1,r-63);
        for(int i=0;i<k;i++)sig[i]=a[i].slice(offset);
        if constexpr(gate==RAND)for(int i=l;i<k;i++)tickets[i]=null_rng()&65535;
        static_assert(gate==SIEVE);
        memset(slot,0,sizeof(U)*buckets);memset(ids,0,sizeof(int)*buckets);
        int pos=0;
        for(int i=1;i<l;i++){
            U x=sig[i];
            for(int j=0;j<i;j++){
                U s=x^sig[j];int key=s&mask;
                slot[key]=s&~U(65535);ids[key]=(i<<13)|j;
            }
        }
        inserts+=bin(l);
        queries+=bin(k-l)*(1+shift);
        for(int rep=0;rep<=shift;rep++){
            int extra=rep?k-rep:-1;
            U z=rep?sig[extra]:0;
            for(int b=l+1;b<k;b++){
                U t=z^sig[b];
                for(int c=l;c<b;c++){
                    U s=t^sig[c];int key=s&mask;
                    {
                        U packed=slot[key];U d=packed^s;
                        if constexpr(gate==SIEVE){if(pop(d>>16)>tau)continue;}
                        if constexpr(gate==NET){if(!accept[sub1(d)][sub2(d)])continue;}
                        if constexpr(gate==RAND){if(int(tickets[b]^tickets[c])>=tau)continue;}
                        int id=ids[key];
                        if(!id)continue;
                        int i=id>>13,j=id&8191;
                        if(!rep){
                            int wt=quad(i,j,b,c);
                            if constexpr(gate==LOG)observe(d,wt);
                        }else if(c!=extra&&b!=extra){
                            int ix[]={i,j,b,c,extra};score<5>(ix);
                        }
                    }
                }
            }
        }
    }
    template<Gate G> void run(int width,int tau,int steps,int shift,long long rounds,int pairsEvery=0){
        auto null=[](U,int){};
        while(!timeup()&&bases<rounds&&best>1){
            next(steps);
            if(pairsEvery && bases%pairsEvery==0)singles_pairs();
            sweep<G>(width,tau,null,shift);
            if(getenv_verify)validate_basis();
        }
    }
    bool getenv_verify=getenv("VALIDATE")!=nullptr;
};



int main(int argc,char** argv){
    try{
        if(argc<5)throw runtime_error("Usage: search H mode seed seconds [start] [rounds]");
        double origin=argc>=6?stod(argv[5]):now();
        U seed=stoull(argv[3]);double limit=stod(argv[4]);
        long long rounds=argc>=7?stoll(argv[6]):(1LL<<61);
        if(getenv("ROUNDS"))rounds=stoll(getenv("ROUNDS"));
        string mode=argv[2];replace(mode.begin(),mode.end(),'-',' ');
        istringstream opt(mode);string method;int width=12,tau=15,steps=4,shift=0,period=0;
        opt>>method>>width>>tau>>steps>>shift>>period;cout<<setprecision(12);
        if(method!="sum")throw runtime_error("SUM only"); static Direct x(argv[1],seed,origin,limit);
        
        if(width==0)width=clamp(int(round(log2(max(1,bin(x.k/2))))),6,16);
        width=min(width,x.r);
        if(width<0||width>16||steps<0||steps>512||shift<0||shift>x.k-x.k/2)throw runtime_error("options");
        if(x.k<32&&!period)period=1;
        x.null_rng.seed(seed^1489154);x.singles_pairs();
        if(x.getenv_verify)x.validate_basis();
        x.run<Direct::SIEVE>(width,tau,steps,shift,rounds,period);
        x.stats();
    }catch(const exception& e){cerr<<e.what()<<endl;return 2;}
}

