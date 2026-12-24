// Variants of the projected join. In the 32-bit variant an index array
// is touched only for candidates; the main comparison fits sixteen lanes.
#define SOLVER_LIBRARY
#include "sweep.cpp"
struct Expert: Solver {
    using Solver::Solver;
    alignas(64) uint32_t keys[TableSize];
    alignas(64) uint16_t ids[TableSize];
    alignas(64) uint8_t cursor[TableSize];
    template<int lg,bool ring,bool shortkey,int pre> inline void scan(){
        constexpr int G=1<<lg;
        int offset=windows()%max(1,r-63);
        for(int j=0;j<R;j++){
            int i=rowid[j];
            U u=(i<0)?(U(1)<<(j-L+C+lg)):a[i].slice(offset);
            U z=u&~U(65535);
            if constexpr(!ring)z=(z&~(U(G-1)<<16))|((u&(G-1))<<16);
            sig[j]=z|(u&mask);
        }
        if constexpr(ring)memset(cursor,0,B/G);
        if constexpr(shortkey)memset(ids,0,B*sizeof(uint16_t));
        else memset(table,0,B*sizeof(U));
        // pre=1 places unit-involving pairs before free-free pairs.
        for(int it=1;it<L;it++){
            int i=(pre && ext)?1+((it+L-2-C)%(L-1)):it;
            U x=sig[i];
            for(int j=0;j<i;j++){
                U q=x^sig[j];
                int idx=q&mask;
                if constexpr(ring){
                    uint8_t& t=cursor[idx>>lg];idx=(idx&-G)|(t++&(G-1));
                }
                if constexpr(shortkey){keys[idx]=uint32_t(q>>16);ids[idx]=uint16_t((i<<8)|j);}
                else table[idx]=(q&~U(65535))|U((i<<8)|j);
            }
        }
        for(int b=L+1;b<R;b++){
            U x=sig[b];
            for(int c=L;c<b;c++){
                U q=x^sig[c];
                int idx=(q&mask)&-G;
                if constexpr(shortkey){
                    uint32_t val=q>>16;
#if defined(__AVX512VPOPCNTDQ__) && !defined(SCALAR)
                    for(int t=idx;t<idx+G;t+=16){
                        __m512i diff=_mm512_xor_si512(_mm512_set1_epi32(val),_mm512_load_si512(keys+t));
                        unsigned m=_mm512_cmp_epu32_mask(_mm512_popcnt_epi32(diff),_mm512_set1_epi32(tau),_MM_CMPINT_LE);
                        while(m){int o=__builtin_ctz(m);m&=m-1;collide(ids[t+o],b,c);}
                    }
#else
                    for(int t=idx;t<idx+G;t++)if(pop(val^keys[t])<=tau)collide(ids[t],b,c);
#endif
                }else if constexpr(lg<=3){
                    visit<lg>(q,b,c);
                }else{
                    for(int t=idx;t<idx+G;t+=8){
                        visit<3>((q&~U(65535))|t,b,c);
                    }
                }
            }
        }
        inserts+=bin(L);queries+=bin(R-L);quick+=1LL*G*bin(R-L);
    }
    template<int lg,bool ring,bool shortkey,int pre=0> void drive(){
        choose(lg);
        if(width<lg||r<64)throw runtime_error("expert variant needs r>=64 and width>=lg");
        if constexpr(shortkey)memset(keys,0,sizeof(keys));
        while(!timeup() && bases<budget_bases && best>1){
            advance();
            if(period && bases%period==0)singles_pairs();
            scan<lg,ring,shortkey,pre>();
            if(check)validate_basis();
        }
    }
    void start_search(string opts){
        replace(opts.begin(),opts.end(),'-',' ');
        istringstream opt(opts);
        string name;int e=0;
        opt>>name>>width>>tau>>steps>>split>>e>>period;
        ext=e==1;
        if(k==0||e<0||e>1)throw runtime_error("arguments");
        singles_pairs();
        if(check)validate_basis();
        if(name=="xd")drive<3,false,false>();
        else if(name=="xp")drive<3,false,false,1>();
        else if(name=="xr")drive<3,true,false>();
        else if(name=="xt")drive<4,false,false>();
        else if(name=="xu")drive<4,true,false>();
        else if(name=="xf")drive<5,false,false>();
        else if(name=="xs")drive<4,false,true>();
        else if(name=="xy")drive<4,true,true>();
        else if(name=="xz")drive<5,false,true>();
        else throw runtime_error("bad mode "+name);
        stats();
    }
};
int main(int argc,char** argv){
    try{
        if(argc<5)throw runtime_error("expert H mode seed seconds [origin] [rounds]");
        double origin=argc>=6?stod(argv[5]):now();
        U seed=stoull(argv[3]);double limit=stod(argv[4]);
        if(!isfinite(limit)||limit<=0.)throw runtime_error("time must be positive");
        cout<<setprecision(12);
        unique_ptr<Expert> s(new Expert(argv[1],seed,origin,limit));
        if(argc>=7)s->budget_bases=stoll(argv[6]);
        if(getenv("ROUNDS"))s->budget_bases=stoll(getenv("ROUNDS"));
        s->start_search(argv[2]);
    }catch(const exception& e){cerr<<e.what()<<endl;return 2;}
}
