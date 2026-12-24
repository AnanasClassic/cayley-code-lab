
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
    int head[65536],link[N*N/8+N],ids[N*N/8+N];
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
    void learn(int width,int threshold,U seed,bool shuffle_labels){
        double mark=elapsed();
        phase="labels";
        const int K=32,blocks=1024;
        vector<Net::Vec> data;vector<int> label;
        auto observe=[&](U x,int w){data.push_back(feature(sub1(x),sub2(x)));label.push_back(w);};
        // Generate the same type of candidates as at test. A separate random walk
        // prevents shifting the random streams of the held-out search.
        auto save_moves=moves,save_windows=windows;
        Bits before[N];copy(a,a+k,before);int cf[N],cp[N];copy(f,f+k,cf);copy(p,p+r,cp);
        moves.seed(seed^31937184);windows.seed(seed^389142615);restart();
        int attempts=0;
        while(int(label.size())<K*blocks&&!timeup()&&attempts++<2000){
            for(int i=0;i<5;i++)change();
            sweep<LOG>(width,threshold,observe,0);
        }
        moves=save_moves;windows=save_windows;
        copy(before,before+k,a);copy(cf,cf+k,f);copy(cp,cp+r,p);
        int ng=int(label.size())/K; if(ng<1||timeup())return;
        double gathered=elapsed();
        Net model(seed^13131);mt19937_64 train(seed^257109);
        if(shuffle_labels)shuffle(label.begin(),label.end(),train);
        for(int it=0;it<240 && !timeup();it++){
            for(int z=0;z<4;z++){
                int pos=K*(train()%ng);
                model.group<K>(data.data()+pos,label.data()+pos,2.0f);
            }
            model.update();
        }
        // Calibrate admission rate against binomial noise; score ties have a
        // deterministic order. No future basis or true matrix answer is used.
        double budget=0,passed=0,overlap=0;
        vector<pair<float,int>> order;
        for(int u=0;u<=24;u++)for(int v=0;v<=24;v++){
            order.push_back({-model.forward(feature(u,v)),u*25+v});
            if(u+v<=threshold)budget+=mass(u)*mass(v);
        }
        sort(order.begin(),order.end());
        for(auto item:order){
            int u=item.second/25,v=item.second%25;
            double m=mass(u)*mass(v);
            if(passed+m/2<=budget){
                accept[u][v]=1;passed+=m;
                if(u+v<=threshold)overlap+=m;
            }
        }
        cout<<"L "<<label.size()<<" "<<gathered-mark<<" "<<elapsed()-gathered<<" "<<budget<<" "<<passed<<" "<<overlap<<"\n";
        model.dump("filter");phase="search";
    }
    template<Gate gate,typename Ob>
    void sweep(int width,int tau,Ob observe,int shift){
        int l=k/2,buckets=1<<width,mask=buckets-1;
        int offset=windows()%max(1,r-63);
        for(int i=0;i<k;i++)sig[i]=a[i].slice(offset);
        if constexpr(gate==RAND)for(int i=l;i<k;i++)tickets[i]=null_rng()&65535;
        if constexpr(gate==CHAIN)fill(head,head+buckets,-1);
        else {memset(slot,0,buckets*sizeof(U));memset(ids,0,buckets*sizeof(int));}
        int pos=0;
        for(int i=1;i<l;i++){
            U x=sig[i];
            for(int j=0;j<i;j++){
                U s=x^sig[j];int key=s&mask;
                if constexpr(gate==CHAIN){
                    link[pos]=head[key];head[key]=pos;ids[pos++]=(i<<10)|j;
                }else {slot[key]=(s&~U(65535))|U((i<<8)|j)&65535;ids[key]=(i<<10)|j;}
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
                    if constexpr(gate==CHAIN){
                        for(int ix=head[key];ix!=-1;ix=link[ix]){
                            int id=ids[ix];quad(id>>10,id&1023,b,c);
                        }
                    }else{
                        U packed=slot[key];U d=packed^s;
                        if constexpr(gate==SIEVE){if(pop(d>>16)>tau)continue;}
                        if constexpr(gate==NET){if(!accept[sub1(d)][sub2(d)])continue;}
                        if constexpr(gate==RAND){if(int(tickets[b]^tickets[c])>=tau)continue;}
                        int id=ids[key];
                        if(!id)continue;
                        int i=id>>10,j=id&1023;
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



// prefix.hpp

// Two non-repeating moves on the XOR group. Each move adds two disjoint
// generators. The stop after move 2 pays for the actual residual bits.
struct Branch{
    static constexpr int K=32,B=4,D=12;
    using Net=Policy<D,16>;
    struct Pair{int i,j;};
    struct Action{
        Pair first,second[B];Net::Vec x;float tail;
    };
    struct Group{
        Action a[K];
        int cost[K];
    };
    struct Bucket{int len;Pair a[B];};
    Code &c;U seed;
    Net model,local,permuted;
    int width;
    string mode;
    vector<Bucket> table;
    mt19937_64 nullseed;
    int number=0;
    vector<Group> train;
    long long wins[11]{},top1[11]{},regret[11]{},regret1[11]{},ties[11]{};
    int best_hold[11];
    const char* labels[11]={"random","weight","votes","joint","local","mlp","permuted","soft","oracle","tail","rl"};
    static Net::Vec mask(Net::Vec y){
        for(int i=6;i<D;i++)y[i]=0;
        return y;
    }
    Branch(Code& code,U sd,string method):c(code),seed(sd),model(sd),local(sd),permuted(sd),
        width(clamp(int(floor(log2(max(1,bin(c.k-c.k/2)))))-3,0,min(14,c.r))),
        mode(method),table(1<<width),nullseed(sd^714459),rl(sd^187635),policy_rng(sd^1628){
        fill(best_hold,best_hold+11,999);
    }

// bandit.inc
    // At most four actions are sampled, without replacement. Only these
    // are evaluated. The baseline uses earlier episodes and no future labels.
    Net rl;
    mt19937_64 policy_rng;
    double baseline=0, rewards=0;
    int episodes=0,updates=0;
    double cdf[49]{};
    int threshold=0;
    static double bin_cdf(int n,int a){
        if(a<0)return 0;
        if(a>=n)return 1;
        double p=ldexp(1.,-n),q=p;
        for(int i=1;i<=a;i++){p*=double(n-i+1)/i;q+=p;}
        return min(1.,q);
    }
    void initialize_tail(){
        int seen=48+width;
        if(c.r<seen)throw runtime_error("overlapping or padded projection");
        int a=0;
        while(bin_cdf(c.r-width,a)<1./(K*B))++a;
        threshold=4+a;
        for(int j=0;j<=48;j++)cdf[j]=bin_cdf(c.r-seen,a-j);
    }
    void reinforce(const Group& g){
        float pred[K],y[K][16],eff[K]{};
        bool live[K];
        for(int j=0;j<K;j++){pred[j]=rl.forward(g.a[j].x,y[j]);live[j]=true;}
        int best=c.n+1;
        for(int step=0;step<4;step++){
            double hi=-1e30,sum=0,p[K]{};
            for(int j=0;j<K;j++)if(live[j])hi=max(hi,double(pred[j]));
            for(int j=0;j<K;j++)if(live[j])sum+=(p[j]=exp(pred[j]-hi));
            double r=generate_canonical<double,53>(policy_rng)*sum;
            int pick=-1;
            for(int j=0;j<K;j++)if(live[j]){
                eff[j]+=p[j]/sum;
                if(pick<0 && (r-=p[j])<0)pick=j;
            }
            if(pick<0){for(int j=K-1;j>=0;j--)if(live[j]){pick=j;break;}}
            live[pick]=false;eff[pick]-=1;
            best=min(best,resolve(g.a[pick]));
        }
        double reward=double(-best);
        if(!episodes)baseline=reward;
        float advantage=(reward-baseline)/sqrt(max(1.,(c.r-width)*.25));
        for(int j=0;j<K;j++)rl.back(g.a[j].x,y[j],advantage*eff[j]);
        baseline+=.04*(reward-baseline);
        rewards+=reward;
        if(!(++episodes%8)){rl.update(.0045f);updates++;}
    }
    void rl_train(){
        auto mc=c.moves,wc=c.windows;
        c.moves.seed(seed^891744);c.windows.seed(seed^3884787);
        c.phase="bandit";c.restart();
        number=0;
        double t=c.elapsed();
        while(number<4096&&!c.timeup()){
            for(int i=0;i<6;i++)c.change();
            batch(false,min(4096,number+8),14);
        }
        cout<<"F rl "<<episodes<<" "<<updates<<" "<<c.elapsed()-t<<" "<<-rewards/max(1,episodes)<<"\n";
        rl.dump("rl");
        c.moves.seed(seed);c.restart();c.windows=wc;
        if(c.moves!=mc)throw logic_error("initial stream mismatch");
    }


    void train_model(Net& net,bool drop,bool shuffle_labels){
        mt19937_64 rnd(seed^1211762);
        for(int it=0;it<300&&!c.timeup();it++){
            for(int z=0;z<4;z++){
                const Group& g=train[rnd()%train.size()];
                Net::Vec xx[K];int w[K];
                for(int j=0;j<K;j++){xx[j]=drop?mask(g.a[j].x):g.a[j].x;w[j]=g.cost[j];}
                if(shuffle_labels)shuffle(w,w+K,rnd);
                net.group<K>(xx,w,2.f);
            }
            net.update(.006);
        }
    }
    inline int resolve(const Action& a){
        int w=c.n+1;
        for(auto y:a.second)w=min(w,c.quad(a.first.i,a.first.j,y.i,y.j));
        return w;
    }
    float priority(int rule,const Action& act,int actual){
        const auto& x=act.x;
        switch(rule){
            case 0:return float(nullseed()&0xffffff);
            case 1:return -x[0];
            case 2:return -x[1]-x[2]-x[3];
            case 3:return -x[6];
            case 4:return local.forward(mask(x));
            case 5:return model.forward(x);
            case 6:return permuted.forward(x);
            case 7:return x[11];
            case 9:return act.tail;
            case 10:return rl.forward(x);
            default:return float(-actual);
        }
    }
    void apply(Group& g,int rule,bool eval){
        pair<float,int> y[K];
        for(int j=0;j<K;j++)y[j]={-priority(rule,g.a[j],eval?g.cost[j]:0),j};
        partial_sort(y,y+4,y+K);
        if(!eval){for(int j=0;j<4;j++)resolve(g.a[y[j].second]);return;}
        int opt=*min_element(g.cost,g.cost+K),w=c.n+1;
        int nopt=count(g.cost,g.cost+K,opt);
        for(int j=0;j<4;j++){
            w=min(w,g.cost[y[j].second]);ties[rule]+=g.cost[y[j].second]==opt;
            if(!j){top1[rule]+=w==opt;regret1[rule]+=w-opt;}
        }
        wins[rule]+=w==opt;regret[rule]+=w-opt;best_hold[rule]=min(best_hold[rule],w);
        if(rule==8)c.seen+=nopt;
    }
    void batch(bool learning,int stop,int rule){
        int l=c.k/2,sz=1<<width;
        int ids[N];iota(ids,ids+c.k,0);shuffle(ids,ids+c.k,c.windows);
        U s[N];int off=c.windows()%max(1,c.r-63);
        for(int i=0;i<c.k;i++)s[i]=c.a[i].slice(off);
        for(Bucket& b:table)b.len=0;
        for(int i=l+1;i<c.k;i++)for(int j=l;j<i;j++){
            int u=ids[i],v=ids[j];
            auto& b=table[(s[u]^s[v])&(sz-1)];
            if(b.len<B)b.a[b.len++]={u,v};
        }
        Group g{};int t=0;
        for(int i=1;i<l;i++)for(int j=0;j<i;j++){
            int u=ids[i],v=ids[j];U h=s[u]^s[v];
            auto &b=table[h&(sz-1)];if(b.len!=B)continue;
            Action& a=g.a[t];a.first={u,v};
            Bits residual=c.a[u];residual.add(c.a[v]);
            int low[3]={17,17,17},high[3]={0,0,0},z[B];float smooth=0;
            for(int d=0;d<B;d++){
                Pair q=a.second[d]=b.a[d];
                U h2=(h^s[q.i]^s[q.j])>>16;z[d]=0;
                for(int j2=0;j2<3;j2++){
                    int bit=pop(h2&65535);h2>>=16;
                    low[j2]=min(low[j2],bit);high[j2]=max(high[j2],bit);
                    z[d]+=bit;
                }
            }
            a.tail=cdf[z[0]]+cdf[z[1]]+cdf[z[2]]+cdf[z[3]];
            sort(z,z+B);
            for(int j2=0;j2<B;j2++)smooth+=expf((21-z[j2])*.35f);
            a.x={(2.f*residual.wt()-c.r)/sqrtf(max(c.r,1)),(low[0]-6)*.5f,(low[1]-6)*.5f,(low[2]-6)*.5f,
                 (high[0]+high[1]+high[2]-30)*.25f,(low[0]+low[1]+low[2]-18)*.25f,
                 (z[0]-20)*.3f,(z[1]-23)*.3f,(z[2]-25)*.3f,(z[3]-28)*.3f,(z[1]-z[0]-3)*.4f,logf(smooth)-1.f};
            if(++t==K){
                if(rule==14)reinforce(g);
                else if(learning||rule<0){
                    for(int e=0;e<K;e++)g.cost[e]=resolve(g.a[e]);
                    if(learning)train.push_back(g);
                    else for(int z2=0;z2<11;z2++)apply(g,z2,true);
                }else apply(g,rule,false);
                t=0;number++;if(number>=stop||(number%64==0&&c.timeup()))return;
            }
        }
    }
    void run(){
        if(c.k<18||c.r<64)throw runtime_error("prefix needs k>=18, r>=64");
        int rule=mode=="diag"?-1:mode=="branch"?5:mode=="joint"?3:mode=="vote"?2:mode=="mix"?7:0;
        initialize_tail();
        if(mode=="tail")rule=9;
        if(mode=="rl")rule=10;
        if(rule<0||rule==10)rl_train();
        number=0;
        if(rule==-1||rule==5){
            auto mc=c.moves,wc=c.windows;
            c.moves.seed(seed^61837187);c.windows.seed(seed^3750901);
            c.phase="labels";c.restart();train.reserve(1024);
            double t=c.elapsed();
            while(number<1024&&!c.timeup()){
                for(int i=0;i<6;i++)c.change();
                batch(true,min(1024,number+8),rule);
            }
            if(train.empty())return;
            double m=c.elapsed();
            train_model(model,false,false);
            if(rule<0){train_model(local,true,false);train_model(permuted,false,true);}
            cout<<"F prefix "<<number<<" "<<m-t<<" "<<c.elapsed()-m<<" "<<width<<"\n";
            model.dump("branch");
            if(rule<0){local.dump("local");permuted.dump("perm");}
            // Regenerate the search basis exactly, using the original seed.
            c.moves.seed(seed);c.restart();c.windows=wc;
            if(c.moves!=mc)throw logic_error("initial stream mismatch");
        }
        c.phase=rule<0?"oracle":"search";number=0;
        int stop=rule<0?4096:2000000000;
        while(!c.timeup()&&number<stop){
            c.next(6);batch(false,rule<0?min(stop,number+8):stop,rule);
        }
        cout<<"F search "<<number<<" "<<width<<"\n";
        if(rule<0)for(int r=0;r<11;r++)cout<<"F eval "<<labels[r]<<" "<<number<<" "<<top1[r]<<" "<<wins[r]<<" "<<regret1[r]<<" "<<regret[r]<<" "<<best_hold[r]<<" "<<ties[r]<<" "<<c.seen<<"\n";
    }
};


#include <sstream>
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
        Direct x(argv[1],seed,origin,limit);
        
        if(width==0)width=clamp(int(round(log2(max(1,bin(x.k/2))))),6,16);
        width=min(width,x.r);
        if(width<0||width>16||steps<0||steps>512||shift<0||shift>x.k-x.k/2)throw runtime_error("options");
        if(x.k<32&&!period)period=1;
        x.null_rng.seed(seed^1489154);x.singles_pairs();
        if(x.getenv_verify)x.validate_basis();
        if(method=="branch" || method=="diag" || method=="vote" || method=="joint" || method=="mix" || method=="blank" || method=="tail" || method=="rl"){
            Branch v(x,seed,method);v.run();
        }else if(method=="mlp"||method=="perm"){
            x.learn(width,tau,seed,method=="perm");
            x.run<Direct::NET>(width,tau,steps,shift,rounds,period);
        }else if(method=="rand"){
            double prob=0;
            for(int i=0;i<=24;i++)for(int j=0;j<=24;j++)if(i+j<=tau)prob+=x.mass(i)*x.mass(j);
            x.run<Direct::RAND>(width,lround(prob*65536),steps,shift,rounds,period);
        }else if(method=="chain")x.run<Direct::CHAIN>(width,tau,steps,0,rounds,period);
        else if(method=="hash")x.run<Direct::HASH>(width,tau,steps,shift,rounds,period);
        else if(method=="sum")x.run<Direct::SIEVE>(width,tau,steps,shift,rounds,period);
        else throw runtime_error("unknown method");
        x.stats();
    }catch(const exception& e){cerr<<e.what()<<endl;return 2;}
}

