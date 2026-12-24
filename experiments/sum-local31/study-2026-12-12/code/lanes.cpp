// Compare projections of 64, 96 or 128 bits; store pair addresses separately.
// Unoccupied slots contain the last entry written there. Reconstruct the
// current-basis word for every candidate, including stale index pairs.
#define RESERVOIR_LIBRARY
#include "reservoir.cpp"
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
