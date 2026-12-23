// Label-free basis updates. A uniform random subset of a pivot clique is
// weighted by the change of a local energy. Optional changes to the projection.
#define SOLVER_LIBRARY
#include "wide.cpp"

struct Pivotal:Solver {
    using Solver::Solver;
    static constexpr int M=2048,Dmax=6;
    int nn[N][Dmax]{},d=0,m=0,cnt[M]{},field[N]{};
    int beta=0,rule=0,restartEvery=0,trials=0,focus=0,potential=0,board=0;
    int inc[17]{};
    double probs[2049]{};
    mt19937_64 rr{0};
    long long proposed=0,legal=0,passed=0;
    void update_counts(){
        fill(cnt,cnt+m,0);
        for(int j=0;j<r;j++)for(int l=0;l<d;l++)cnt[nn[p[j]][l]]++;
        for(int c=0;c<m;c++)if(cnt[c]==0||cnt[c]>16)throw logic_error("pivot counts");
    }
    void graph(U seed){
        if(h.empty() || h.size()>M||r>512||r<64||k<8)throw runtime_error("shape");
        m=h.size();rr.seed(seed^148971);
        for(auto& row:h)if(row.wt()<2||row.wt()>16)throw runtime_error("row weights");
        for(int i=0;i<n;i++){
            int t=0;
            for(int j=0;j<m;j++)if(h[j].at(i)){
                if(t==Dmax)throw runtime_error("column weight");
                nn[i][t++]=j;
            }
            if(i==0)d=t;
            if(t!=d||d<2)throw runtime_error("regular columns");
        }
        auto f=[&](int t){
            if(potential==1)return t==1?80:0;
            if(potential==2)return int(round(800*log1p(exp(-.45*t))));
            if(potential==3)return (t==1?24:0)+t*(t-1)*6;
            if(potential==4)return (t==1?-24:0)+t*(t-1)*9;
            if(potential==5)return t*(t-1)*8-(t>5?int((t-5)*(t-5)*7):0);
            if(potential==6)return t*(t-1)*8+(t>5?int((t-5)*(t-5)*7):0);
            return t*(t-1)*8;
        };
        for(int t=1;t<=16;t++)inc[t]=f(t)-f(t-1);
        for(int j=-1024;j<=1024;j++)probs[1024+j]=exp(beta*j/1600.);
        update_counts();
    }
    inline double unit(){return double(rr()>>11)*0x1.0p-53;}
    inline int draw(int w){return uniform_int_distribution<int>(0,w-1)(moves);}
    template<int D> inline int decrease(int v){
        int cost=0;for(int u=0;u<D;u++)cost-=inc[cnt[nn[v][u]]--];return cost;
    }
    template<int D> inline int increase(int v){
        int cost=0;for(int u=0;u<D;u++)cost+=inc[++cnt[nn[v][u]]];return cost;
    }
    template<int D,int W> inline void exchange(int i,int j){
        ++passed;++swaps;
        Bits t=a[i];t.flip(j);
        for(int l=0;l<k;l++){
            U q=0-U(a[l].at(j));
            for(int u=0;u<W;u++)a[l].w[u]^=q&t.w[u];
        }
        a[i]=t;a[i].flip(j);swap(f[i],p[j]);
    }
    template<int D,int W> inline void elementary(){
        int i=draw(k),j=draw(r);
        proposed++;
        if(!a[i].at(j))return;
        legal++;
        int q=decrease<D>(p[j]);q+=increase<D>(f[i]);
        if(abs(q)>1024)throw logic_error("delta outside range");
        if(q<0 && unit()>=probs[1024+q]){
            decrease<D>(f[i]);increase<D>(p[j]);return;
        }
        exchange<D,W>(i,j);
    }
    template<int D,int W> inline void clique(){
        const bool pin_free=rule==1?true:rule==2?false:bool(moves()&1);
        int fixed=draw(pin_free?k:r),size=pin_free?r:k;
        int taken[32],id[32],num=0;
        double weights[32],total=0.;
        for(int b=0;b<trials;){
            int q=draw(size);
            bool seen=false;for(int u=0;u<b;u++)seen|=taken[u]==q;
            if(seen)continue;
            taken[b++]=q;
            int i=pin_free?fixed:q,j=pin_free?q:fixed;
            proposed++;
            if(!a[i].at(j))continue;
            legal++;
            int change=decrease<D>(p[j]);change+=increase<D>(f[i]);
            decrease<D>(f[i]);increase<D>(p[j]);
            if(abs(change)>1024)throw logic_error("delta outside range");
            id[num]=q;
            weights[num]=probs[1024+change];total+=weights[num++];
        }
        if(!num)return;
        double z=unit()*(total+(rule==4?0.:1.));
        if(z>=total)return;
        int at=0;while(at+1<num && z>=weights[at]){z-=weights[at];at++;}
        if(rule==4 && weights[at]<1. && unit()*(total+1.-weights[at])>=total)return;
        int i=pin_free?fixed:id[at],j=pin_free?id[at]:fixed;
        decrease<D>(p[j]);increase<D>(f[i]);exchange<D,W>(i,j);
    }
    template<int D,int W> inline void walk(){
        if(bases && bases%restartEvery==0){restart();update_counts();}
        else if(rule)for(int c=0;c<steps;c++)clique<D,W>();
        else for(int c=0;c<steps;c++)elementary<D,W>();
        bases++;
    }
    template<int D> inline void progress(){
        if(r<=128)walk<D,2>();else if(r<=256)walk<D,4>();else walk<D,8>();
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
        opt>>name>>beta>>rule>>trials>>steps>>focus>>tau>>restartEvery>>potential;
        if(!opt||rule<0||rule>4||beta<0||beta>150||steps<1||steps>1024||trials<1||trials>32||trials>min(k,r)||restartEvery<1)throw runtime_error("bad mode");
        opt>>width>>split;
        if(name=="pa")board=0;else if(name=="pd")board=3;else throw runtime_error("name");
        graph(seed);choose(board);singles_pairs();
        while(!timeup()&&bases<budget_bases&&best>1){
            switch(d){
            case 2:progress<2>();break;case 3:progress<3>();break;
            case 4:progress<4>();break;case 5:progress<5>();break;default:progress<6>();break;
            }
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
int main(int argc,char** argv){
    try{
        if(argc<5)throw runtime_error("pivotal H method seed seconds [origin] [rounds]");
        double origin=argc>=6?stod(argv[5]):now();U seed=stoull(argv[3]);double limit=stod(argv[4]);
        if(!isfinite(limit)||limit<=0.)throw runtime_error("budget must be finite and positive");
        cout<<setprecision(12);
        unique_ptr<Pivotal> s(new Pivotal(argv[1],seed,origin,limit));
        if(argc>=7&&stoll(argv[6]))s->budget_bases=stoll(argv[6]);
        if(getenv("TIES"))s->tie_limit=atoi(getenv("TIES"));
        s->execute(argv[2],seed);
    }catch(const exception& e){cerr<<e.what()<<endl;return 2;}
}
