// Matched intervention. Common systematic-basis, pair, filter and scoring loops.
// Modes S and L exactly replay the corresponding historical search trajectories.
// No code parameters, targets or generator labels are given to the solver.
#define LANES_LIBRARY
#include "lanes.cpp"
struct Matched:Lanes{
    using Lanes::Lanes;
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
            else memset(ids,0,B*sizeof(uint16_t));
        }
        if constexpr(Queue)memset(curs,0,(B/G)*sizeof(uint16_t));
        for(int i=1;i<L;i++){
            const U x=index[i],y=sig[i];
            for(int j=0;j<i;j++){
                int slot=x^index[j];
                if constexpr(Queue){
                    const int group=slot/G;
                    slot=group*G+(curs[group]++&(G-1));
                }
                const int id=(i<<8)|j;
                if constexpr(Pack)table[slot]=((y^sig[j])<<16)|U(id);
                else{table[slot]=y^sig[j];ids[slot]=id;}
            }
        }
    }
    template<int D,bool Pack>inline void hit(int slot,int i,int j){
        const int z=Pack?(table[slot]&65535):ids[slot];
        if(!z)return;
        if(check){
            if(!(0<=(z&255)&&(z&255)<(z>>8)&&(z>>8)<L&&L<=j&&j<i&&i<k))throw logic_error("address");
            hash(trace,((U(i)<<32)|(U(j)<<16)|U(z))^U(bases));
        }
        if(full){
            const int id[4]={z>>8,z&255,i,j};
            score<4>(id);
        }else candidate<D>(z,i,j);
    }
    template<int D,int G,bool Pack>inline void probe(){
        for(int i=L+1;i<k;i++){
            const U x=index[i],y=sig[i];
            for(int j=L;j<i;j++){
                const int s=(x^index[j])&~U(G-1);
                U rhs=y^sig[j];
                if constexpr(Pack)rhs<<=16;
#if defined(__AVX512VPOPCNTDQ__) && !defined(SCALAR)
                U hits=0;
                for(int t=0;t<G;t+=8){
                    __m512i z=_mm512_xor_si512(_mm512_set1_epi64(rhs),_mm512_load_si512(table+s+t));
                    if constexpr(Pack)z=_mm512_srli_epi64(z,16);
                    z=_mm512_popcnt_epi64(z);
                    hits|=U(_mm512_cmp_epu64_mask(z,_mm512_set1_epi64(tau),_MM_CMPINT_LE))<<t;
                }
                while(hits){
                    int t=__builtin_ctzll(hits);hits&=hits-1;hit<D,Pack>(s+t,i,j);
                }
#else
                for(int t=0;t<G;t++){
                    U u=rhs^table[s+t];
                    if constexpr(Pack)u>>=16;
                    if(__builtin_expect(pop(u)<=tau,0))hit<D,Pack>(s+t,i,j);
                }
#endif
            }
        }
    }
    template<int D,int G,bool Pack>void execute(){
        while((elapsed()<end_time || bases<base_goal || quick<fast_goal || checks<full_goal)
              &&bases<budget_bases&&best>1){
            advance_b<D>();
            prepare<G>();
            if(fifo)fill_list<G,Pack,true>();else fill_list<G,Pack,false>();
            if(check){
                for(int i=0;i<B;i++)valid+=Pack?bool(table[i]&65535):bool(ids[i]);
            }
            probe<D,G,Pack>();
            inserts+=bin(L);queries+=bin(k-L);quick+=1LL*G*bin(k-L);
        }
    }
    template<int D,bool Pack>void groups(){
        switch(way){
            case 3:execute<D,8,Pack>();break;
            case 4:execute<D,16,Pack>();break;
            case 5:execute<D,32,Pack>();break;
            case 6:execute<D,64,Pack>();break;
            default:throw runtime_error("group");
        }
    }
    template<int D>void run(){
        if(packed)groups<D,true>();else groups<D,false>();
    }
    void go(string str){
        replace(str.begin(),str.end(),'-',' ');
        istringstream opt(str);string nm;
        opt>>nm>>way>>softbits>>tau>>fifo>>keep>>sample>>packed>>full>>ratio>>steps;
        if(!opt||nm!="m"||r<64||r>512||k<8||k>512||way<3||way>6||softbits<16||
          softbits>64||tau<1||tau>48||(unsigned)fifo>1||(unsigned)keep>1||(unsigned)packed>1||
          (unsigned)full>1||(packed&&softbits>48)||sample<0||sample>3||(sample==0&&softbits!=48)||
          ratio<10||ratio>800||steps<1||steps>512)throw runtime_error("invalid method or shape");
        width=clamp(int(round(log2(max(1,bin(k/2))*ratio/100.))),6,16);
        actual=min(softbits,r-width);
        if(actual!=softbits)tau=clamp(int(round(actual*.5+(tau-.5*softbits)*sqrt(double(actual)/softbits))),1,48);
        choose(way);singles_pairs();
        end_time=limit;
        if(getenv("FLOOR_WORK")&&budget_bases==numeric_limits<long long>::max()){
            const long long chunk=64LL*bin(k-L);
            fast_goal=((400000000+chunk-1)/chunk)*chunk;
            base_goal=fast_goal/(16LL*bin(k-L));
            full_goal=checks+200000;
            limit+=100.;
        }
        restartEvery=2048;
        memset(table,0,sizeof(table));memset(ids,0,sizeof(ids));
        if(r<=128)run<2>();else if(r<=256)run<4>();else run<8>();
        if((bases<base_goal||quick<fast_goal||checks<full_goal)&&best>1)
            throw logic_error("fixed work incomplete");
        stats();
        cout<<"F goals "<<base_goal<<" "<<fast_goal<<" "<<full_goal<<" "<<end_time<<char(10);
        cout<<"F m "<<path<<" "<<trace<<" "<<valid<<" "<<tau<<" "<<B<<" "<<L<<" "<<actual<<"\n";
    }
};
int main(int argc,char**argv){
    try{
        if(argc<5)throw runtime_error("matched H mode seed seconds [origin] [rounds]");
        double start=argc>=6?stod(argv[5]):now();
        cout<<setprecision(12);
        auto s=make_unique<Matched>(argv[1],stoull(argv[3]),start,stod(argv[4]));
        if(argc>=7&&stoll(argv[6]))s->budget_bases=stoll(argv[6]);
        s->go(argv[2]);
    }catch(const exception&e){cerr<<e.what()<<endl;return 2;}
}
