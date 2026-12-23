// Direct minimum-distance computation; no input bound, family or known word.
// A shared search supplies an incumbent. The exact pass certifies the absence
// of strictly lighter words. Only whole completed layers strengthen a bound.
#define LAYER_LIBRARY
#include "layer.cpp"
#include <tuple>
#if defined(__AVX512VPOPCNTDQ__)
#include <immintrin.h>
#endif
struct Done{};
struct Direct:Layer{
    using Layer::Layer;
    bool even=false;
    int lower=1,stages=0,upper_after_probe=-1,estimated=0;
    I charged=0;
    double probe_time=0;
    int precision=1;
    bool validate=getenv("VALIDATE")!=nullptr;
    void announce(int wt,const Bits&x){
        if(wt>=best)return;
        verify(x,wt);
        double t=elapsed();if(t>=limit)throw Timeout{};
        best=wt;
        if(best<lower)throw logic_error("inconsistent lower bound");
        cout<<"W "<<t<<" "<<wt;
        for(int i=0;i<n;i++)if(x.at(i))cout<<" "<<i+1;
        cout<<"\n";
        if(best==lower)throw Done{};
    }
    template<int D> inline void vchange(){
        if(!r)return;
        for(int it=0;it<32;it++){
            int i=moves()%k,j=moves()%r;if(!a[i].at(j))continue;
            Bits v=a[i];v.flip(j);
            for(int y=0;y<k;y++){
                U q=0-U(a[y].at(j));for(int f=0;f<D;f++)a[y].w[f]^=v.w[f]&q;
            }
            a[i]=v;a[i].flip(j);swap(f[i],p[j]);swaps++;break;
        }
    }
    template<int D> inline void trymsg(int i,int j=-1,int l=-1,int m=-1){
        const int d=(j<0?1:l<0?2:4);
        int w=d;
        U hit[D];
        for(int t=0;t<D;t++){
            U z=a[i].w[t];
            if(j>=0)z^=a[j].w[t];
            if(l>=0)z^=a[l].w[t]^a[m].w[t];
            hit[t]=z;w+=pop(z);
        }
        checks++;
        if(__builtin_expect(w<best,0)){
            Bits x;
            for(int y:{i,j,l,m})if(y>=0)x.flip(f[y]);
            for(int t=0;t<r;t++)if((hit[t>>6]>>(t&63))&1)x.flip(p[t]);
            announce(w,x);
        }
    }
    template<int D> void probe(int rounds){
        int L=k/2,sz=64;
        while(sz<bin(L))sz*=2;
        sz=min(sz,2048);
        if(r<11)sz=min(sz,1<<r);
        int bits=__builtin_ctz(sz),lim=max(1,r-bits+1);
        int pairs[2048]{},sig[128];
        for(int step=0;step<rounds;step++){
            if(step){
                if((step&2047)==0)restart();
                else{vchange<D>();vchange<D>();vchange<D>();}
            }
            bases++;
            if(validate&&!(step%64))validate_basis();
            if((step&15)==0||k<12){
                for(int i=0;i<k;i++){
                    trymsg<D>(i);
                    for(int j=0;j<i;j++)trymsg<D>(i,j);
                }
            }
            if(k>=4){
                int offset=windows()%lim;
                for(int i=0;i<k;i++)sig[i]=int(a[i].slice(offset)&(sz-1));
                for(int i=1;i<L;i++)for(int j=0;j<i;j++)pairs[sig[i]^sig[j]]=(i<<8)|j;
                for(int i=L+1;i<k;i++)for(int j=L;j<i;j++){
                    int v=pairs[sig[i]^sig[j]];if(v)trymsg<D>(i,j,v>>8,v&255);
                }
            }
            if(!(step&7)){
                tick();
                if(best<=estimated-3||elapsed()>=.09*limit||precision==0)break;
            }
        }
    }
    void upper_probe(){
        even=true;
        for(int i=0;i<k;i++)if(!(a[i].wt()&1))even=false;
        if(even)lower=2;
        estimated=guess();
        int goal=max(0,estimated-1);
        auto estimator=Alloc(n,k,goal);
        I work=min(estimator.full(false,8).cost,estimator.disjoint(true).cost);
        int rounds=int(clamp<I>(work/24000,30,24000));
        if(precision==0)rounds=1;
        if(r<=64)probe<1>(rounds);else if(r<=128)probe<2>(rounds);else if(r<=192)probe<3>(rounds);else probe<4>(rounds);
        probe_time=elapsed();upper_after_probe=best;
    }
    struct Pairs {
        alignas(64) U v[4][8192];
        int first[8192],second[8192];
        Pairs():ready(false){}
        bool ready=false;
        void init(const System&A,int k,int L){
            int pos=0;
            for(int i=1;i<k;i++)for(int j=0;j<i;j++,pos++){
                for(int u=0;u<L;u++)v[u][pos]=A.row[u][i]^A.row[u][j];
                first[pos]=i;second[pos]=j;
            }
            ready=true;
        }
    };
    void success(const System&A,Vec msg,int wt){
        Bits x;U tail[4]{};
        while(msg){
            int i=bitof(msg);msg&=msg-1;
            x.flip(A.coord[i]);for(int j=0;j<4;j++)tail[j]^=A.row[j][i];
        }
        for(int j=0;j<r;j++)if((tail[j>>6]>>(j&63))&1)x.flip(A.coord[k+j]);
        announce(wt,x);
    }
    inline void work(int cnt){
        batch+=cnt;
        if(batch>131071){completed+=batch;batch=0;tick();}
    }
    template<int D> inline void last2(const System&A,Pairs&Dp,int m,int w,Vec msg,State<D>x){
        int cnt=bin(m);
        work(cnt);
        int maxpar=best-w-1;
        if(maxpar<0)return;
        int j=0;
#if defined(__AVX512VPOPCNTDQ__) && !defined(SCALAR)
        for(;j+8<=cnt;j+=8){
            __m512i wt=_mm512_setzero_si512();
            for(int f=0;f<D;f++){
                auto u=_mm512_xor_si512(_mm512_set1_epi64(x.v[f]),_mm512_load_si512(Dp.v[f]+j));
                wt=_mm512_add_epi64(wt,_mm512_popcnt_epi64(u));
            }
            unsigned mask=_mm512_cmp_epu64_mask(wt,_mm512_set1_epi64(maxpar),_MM_CMPINT_LE);
            while(mask){
                int h=j+__builtin_ctz(mask);mask&=mask-1;
                int v=w;for(int f=0;f<D;f++)v+=pop(x.v[f]^Dp.v[f][h]);
                if(v<best)success(A,msg|unit(Dp.first[h])|unit(Dp.second[h]),v);
                maxpar=best-w-1;if(maxpar<0)return;
            }
        }
#endif
        for(;j<cnt;j++){
            int v=0;for(int f=0;f<D;f++)v+=pop(x.v[f]^Dp.v[f][j]);
            if(__builtin_expect(v<=maxpar,0)){
                success(A,msg|unit(Dp.first[j])|unit(Dp.second[j]),w+v);
                maxpar=best-w-1;if(maxpar<0)return;
            }
        }
    }
    template<int D> void choose_exact(const System&A,Pairs&P,int m,int c,int w,Vec msg,State<D>x){
        if(c==2)last2(A,P,m,w,msg,x);
        else if(c==1){
            work(m);
            if(w<best)for(int j=0;j<m;j++){
                int wt=w+x.add(A,j).weight();
                if(wt<best)success(A,msg|unit(j),wt);
            }
        }else for(int j=c-1;j<m;j++)choose_exact(A,P,j,c-1,w,msg|unit(j),x.add(A,j));
    }
    template<int D> void layer(const System&A,Pairs&P,int s,int lo,int hi){
        if(k-s>=63)throw runtime_error("tail");
        if(hi>2&&!P.ready)P.init(A,k,D);
        State<D>x;
        int h=0;Vec mask=0;
        for(U j=0;j<(U(1)<<(k-s));j++){
            if(j){
                int i=s+__builtin_ctzll(j);
                x=x.add(A,i);mask^=unit(i);h+=(mask&unit(i))?1:-1;
                if(!lo){
                    work(1);int w=x.weight()+h;
                    if(w<best)success(A,mask,w);
                }
            }
            for(int c=max(1,lo);c<hi;c++)choose_exact(A,P,s,c,h+c,mask,x);
        }
    }
    struct Step{int i,q,effect;I cost;};
    void solve(Packing&mat,string method,int W,int B){
        stages++;double st=elapsed();
        auto c=design(mat,W,B,method);
        int L=int(c.cells.size());
        vector<System> a1(L);
        vector<unique_ptr<Pairs>> pair(L);
        for(int j=0;j<L;j++){
            prepare(mat,c.cells[j].region.t,a1[j]);
            pair[j]=make_unique<Pairs>();
        }
        Alloc pricing(n,k,W);
        auto point=[&](int i,int q){
            auto&x=c.cells[i];return q*x.mult+int(!x.region.u.empty()&&(q&1))*x.mult;
        };
        auto price=[&](int i,int q)->I{
            if(!q)return 0;
            int s=c.cells[i].size();
            return method=="bz"?pricing.C[k][k-s+q]:pricing.C[s][q];
        };
        total_cost=clamp_cost(Wide(total_cost)+c.cost);
        c.print(W);
        cout<<"F "<<c.name<<" "<<samples<<" "<<pool<<" "<<proposals<<" "<<packs<<"\n";
        vector<int> level(L);int cert=0;
        plan_time+=elapsed()-st;
        double search_start=elapsed();
        for(;;){
            tick();Step next{-1,0,1,inf};
            for(int j=0;j<L;j++)if(level[j]<c.cells[j].q){
                int q=level[j]+1;
                while(q<c.cells[j].q&&point(j,q)==point(j,level[j]))q++;
                Step u{j,q,point(j,q)-point(j,level[j]),price(j,q)-price(j,level[j])};
                if(u.effect<=0)throw logic_error("empty step");
                if(next.i<0||Wide(u.cost)*next.effect<Wide(next.cost)*u.effect)next=u;
            }
            if(next.i<0)break;
            int i=next.i,s=c.cells[i].size(),lo=level[i],hi=next.q;
            if(method=="bz"){if(lo)lo+=k-s;hi+=k-s;s=k;}
            I start=completed+batch;
            if(r<=64)layer<1>(a1[i],*pair[i],s,lo,hi);
            else if(r<=128)layer<2>(a1[i],*pair[i],s,lo,hi);
            else if(r<=192)layer<3>(a1[i],*pair[i],s,lo,hi);
            else layer<4>(a1[i],*pair[i],s,lo,hi);
            if(completed+batch-start!=next.cost)throw logic_error("mismatch in enumeration");
            tick();charged+=next.cost;
            cert+=next.effect;level[i]=next.q;
            int d=(cert+c.b-1)/c.b;
            if(next.q>c.cells[i].size())d=n+1;
            if(even&&(d&1))d++;
            lower=max(lower,min(d,best));
            cout<<"L "<<i<<" "<<next.q<<" "<<next.cost<<" "<<cert<<" "<<lower<<" "<<elapsed()<<"\n";
            if(lower>=best)break;
        }
        kernel_time+=elapsed()-search_start;
        if(lower<best&&lower<=W)throw logic_error("unfinished cover");
    }
    void direct(string method,int B){
        if(k>128||n>256)throw runtime_error("direct needs k<=128, n<=256");
        bool timeout=false;
        try{
            upper_probe();
            Packing mat(generator(),k);
            while(lower<best){
                int target=min(best-1,max(lower,estimated+2+2*stages));
                if(even)target-=target&1;
                if(target<lower)throw logic_error("lower parity");
                solve(mat,method,target,B);
            }
        }catch(Done&){
            lower=best;
        }catch(Timeout&){timeout=lower<best;}
        if(!timeout&&best>n)throw logic_error("missing incumbent");
        cout<<"R "<<(timeout?"timeout":"exact")<<" "<<n<<" "<<k<<" "<<lower<<" "<<(best<=n?best:0)
            <<" "<<even<<" "<<stages<<" "<<bases<<" "<<checks<<" "<<upper_after_probe<<" "<<estimated
            <<" "<<completed+batch<<" "<<charged<<" "<<total_cost<<" "<<probe_time<<" "<<plan_time
            <<" "<<kernel_time<<" "<<elapsed()<<" "<<visits<<"\n";
    }
};
#ifndef DIRECT_LIBRARY
int main(int argc,char**argv){
    try{
        if(argc<5)throw runtime_error("direct H method seed seconds [origin] [max-multiplicity] [warm-flag]");
        cout<<setprecision(12);
        double start=argc>5&&stod(argv[5])!=0?stod(argv[5]):now();U seed=stoull(argv[3]);
        auto s=make_unique<Direct>(argv[1],seed,start,stod(argv[4]));
        s->seed=seed;if(argc>7)s->precision=stoi(argv[7]);
        s->direct(argv[2],argc>6?stoi(argv[6]):7);
    }catch(const exception&e){cerr<<e.what()<<endl;return 2;}
}
#endif
