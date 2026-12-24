// Single-pivot kernels on a sparse presentation. Pair energy is in units of one shared check.
// centre=100 removes degree components, tilt adds a column-degree penalty in units of .01.
#define SOLVER_LIBRARY
#include "wide.cpp"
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
