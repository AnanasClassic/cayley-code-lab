// An optional second index over the same list. Each bank has B cells.
// Offset lists for the two banks are consecutive halves of 'offsets'.
int engine=0,Hbits=0,parlen=0,slot_cap=0;
alignas(64) U tbl[2*TableSize]{};
alignas(64) uint16_t which[2*TableSize]{},head[2*TableSize]{};
alignas(64) unsigned second[N]{};
void layout(){
    slot_cap=engine?2*B:B;
    Hbits=width-chunklog;
    if(engine&&scans<2)throw logic_error("need two groups");
    if(engine&&r<2*Hbits+64)throw logic_error("residual too short");
    if(!engine||engine==1)return;
    const int probes=scans/2;
    if(probes>Hbits)throw logic_error("address too short");
    for(int t=0;t<probes;t++)offsets[t+probes]=offsets[t];
    if(engine==2||engine==4){
        parlen=engine==2?Hbits-(probes-1):1;
        for(int t=probes;t<scans;t++)offsets[t]^=1u<<(width-1);
    }
}
template<bool multi> inline void read_slices(){
    const unsigned off=windows()%(r-width-63);
    const int extra=(off+width+64)%r;
    const unsigned low=(1u<<chunklog)-1;
    const unsigned hard=mask&~low;
    for(int i=0;i<k;i++){
        const Bits &a0=a[i];
        unsigned h0=a0.slice(off)&hard;
        index[i]=h0;sig[i]=a0.slice(off+width);
        if constexpr(multi){
            unsigned y=a0.slice(extra);
            if(extra+Hbits>r)y|=unsigned(a0.w[0])<<(r-extra);
            y=(y<<chunklog)&hard;
            if(engine==1)y=h0;
            if(parlen){
                unsigned parity=__builtin_parity(h0>>(width-parlen));
                y=(y&~(1u<<(width-1)))|(parity<<(width-1));
            }
            second[i]=y;
        }
    }
    if(pad&1)index[L-1]=sig[L-1]=second[L-1]=0;
    if(pad&2)index[k-1]=sig[k-1]=second[k-1]=0;
    if(check){
        validate_basis();
        for(int j=0;j<k;j++){
            hash(path,f[j]);for(int w=0;w<(r+63)/64;w++)hash(path,a[j].w[w]);
            if(rowid[j]==k)continue;
            const Bits& t=a[j];
            unsigned addr=0,x=0;
            for(int i=0;i<Hbits;i++){
                x|=unsigned(t.at(off+chunklog+i))<<i;
                addr|=unsigned(t.at((extra+i)%r))<<i;
            }
            if(parlen){
                unsigned bit=0;
                for(int l=Hbits-parlen;l<Hbits;l++)bit^=x>>l&1;
                addr=(addr&~(1u<<(Hbits-1)))|(bit<<(Hbits-1));
            }
            if(engine==1)addr=x;
            if(x!=(index[j]>>chunklog)||(multi&&addr!=(second[j]>>chunklog)))throw logic_error("projection");
            for(int i=0;i<64;i++)if((sig[j]>>i&1)!=U(t.at(off+width+i)))throw logic_error("signature");
        }
        for(int i=0;i<r;i++)hash(path,p[i]);
    }
}
template<int K,bool multi> inline void fill_banks(){
    if(!keep)memset(which,0,slot_cap*sizeof(uint16_t));
    memset(head,0,(slot_cap/K)*sizeof(uint16_t));
    for(int i=1;i<L;i++){
        unsigned x=index[i],x2=second[i];U v=sig[i];
        for(int j=0;j<i;j++){
            unsigned a=x^index[j],id=(i<<8)|j,t=a+(head[a/K]++&(K-1));U bits=v^sig[j];
            which[t]=id;tbl[t]=bits;
            if constexpr(multi){
                unsigned u=B+(x2^second[j]),s=u+(head[u/K]++&(K-1));
                which[s]=id;tbl[s]=bits;
            }
        }
    }
    if(check)for(int i=0;i<slot_cap;i++){
        valid+=!!which[i];
        if(!keep&&which[i]){
            int k1=which[i]>>8,k2=which[i]&255;
            unsigned dest=i>=B?B+(second[k1]^second[k2]):unsigned(index[k1]^index[k2]);
            if(dest!=unsigned(i/K*K)||tbl[i]!=(sig[k1]^sig[k2]))throw logic_error("slot");
        }
    }
}
template<int D,int K,int P,bool multi> inline void lookup(){
    static_assert(K%8==0&&K*P<=64&&(!multi||P>=2));
    constexpr int fraction=multi?P/2:P;
#if defined(__AVX512VPOPCNTDQ__) && !defined(SCALAR)
    const __m512i limit64=_mm512_set1_epi64(tau);
#endif
    for(int i=L+1;i<k;i++){
        const unsigned x=index[i],x2=second[i];const U y=sig[i];
        for(int j=L;j<i;j++){
            const unsigned h=x^index[j],h2=multi?B+(x2^second[j]):0;
            const U value=y^sig[j];U hits=0;
#if defined(__AVX512VPOPCNTDQ__) && !defined(SCALAR)
            __m512i rhs=_mm512_set1_epi64(value);
#pragma GCC unroll 8
            for(int u=0;u<K*P;u+=8){
                unsigned start=(u/K<fraction?h:h2)^offsets[u/K];
                auto z=_mm512_load_si512(tbl+start+(u%K));
                auto pc=_mm512_popcnt_epi64(_mm512_xor_si512(rhs,z));
                hits|=U(_mm512_cmp_epu64_mask(pc,limit64,_MM_CMPINT_LE))<<u;
            }
#else
            for(int u=0;u<K*P;u++){
                unsigned start=(u/K<fraction?h:h2)^offsets[u/K];
                hits|=U(pop(tbl[start+(u%K)]^value)<=tau)<<u;
            }
#endif
            while(hits){
                int t=__builtin_ctzll(hits);hits&=hits-1;
                int addr=((t/K<fraction?h:h2)^offsets[t/K])+(t%K);
                joined<D>(addr,i,j);
            }
        }
    }
}
template<int D,int K,int P,bool multi> void runbanks(){
    while((elapsed()<end_time||bases<base_goal||quick<fast_goal||checks<full_goal)
                 &&bases<budget_bases&&best>1){
        advance_b<D>();read_slices<multi>();fill_banks<K,multi>();lookup<D,K,P,multi>();
        inserts+=(multi?2:1)*bin(L);queries+=bin(k-L);quick+=1LL*K*P*bin(k-L);
    }
}
template<int D,int K,int P>void search(){
    if(engine){
        if constexpr(P>=2)runbanks<D,K,P,true>();
        else throw logic_error("bank count");
    }else runbanks<D,K,P,false>();
}
