// Generic minimum-weight search with parity-biased pivots and bounded per-prefix lists.
// Input is a binary H, without family labels, targets or example words.
#define TEMPER_LIBRARY
#include "temper.cpp"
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
