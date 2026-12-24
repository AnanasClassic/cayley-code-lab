// Optional order-four search in a projection with a unique lift.
// Pair indices are local to the current random permutation. Lists are fresh.
// The two sentinel rows encode the zero label on each side.
struct PairBins{
    struct alignas(64) Bank{U x[8];};
    vector<Bank> val;
    vector<array<unsigned,8>> id;
    vector<unsigned> count;
    vector<int> h;
    vector<U> key,sig;
    int L=0,M=0,addr=0,span=0,threshold=0;
    bool single=false;
    long long pushed=0,asked=0,filled=0,miss=0,passed=0;
    U pattern=923047123;
    mt19937_64 rnd;
    static U mask0(int w){return w==64?~U(0):((U(1)<<w)-1);}
    // Extract at most 64 contiguous bits from a circle of size t.
    static inline U block(const Bits&x,int t,int i,int w){
        if(i>=t)i-=t;
        if(i+w<=t)return x.slice(i)&mask0(w);
        int q=t-i;
        return (x.slice(i)&mask0(q))|((x.w[0]&mask0(w-q))<<q);
    }
    void setup(int m,int t,int style,int tweak,int cut,U seed){
        if(m<8||m>512||t<32)throw logic_error("unsupported projected size");
        M=m;L=M/2;single=style&2;
        rnd.seed(seed^184908813411ULL);
        addr=clamp(int(round(log2(bin(L+1)/8.)))+tweak,1,min(t-16,14));
        span=min(t-addr,64);threshold=(cut*span+32)/64;
        val.resize(1<<addr);id.resize(1<<addr);count.resize(1<<addr);
        h.resize(M+2);key.resize(M+2);sig.resize(M+2);
        // Keep one genuine row for the stable backup if all eight slots are empty.
        iota(h.begin(),h.end(),0);
    }
    template<int D,class Visit>void pass(int t,const vector<Bits>&a,const vector<Bits>&z,Visit&visit,bool debug){
        shuffle(h.begin(),h.begin()+M,rnd);
        U random0=rnd();int offset=int(random0%t);pattern=(pattern^random0)*1099511628211ULL;
        for(int i=0;i<M;i++){
            int u=h[i];pattern=(pattern^U(u))*1099511628211ULL;
            key[i]=block(a[u],t,offset,addr);
            sig[i]=block(a[u],t,offset+addr,span);
        }
        fill(count.begin(),count.end(),0);
        // Each side has every singleton and pair, exactly once.
        for(int j=0;j<L;j++)for(int e=0;e<=j;e++){
            int i=e==j?M:e;
            int pos=int(key[i]^key[j]);
            unsigned u=(count[pos]++)&7;
            val[pos].x[u]=sig[i]^sig[j];
            id[pos][u]=(i<<16)|j;
        }
        pushed+=bin(L+1);
        for(int j=L;j<M;j++)for(int e=L;e<=j;e++){
            int i=e==j?M+1:e;
            int pos=int(key[i]^key[j]);int size=min(8,int(count[pos]));
            U x=sig[i]^sig[j];
            unsigned code=0;int least=65;
            auto inspect=[&](unsigned q){
                int aa=q>>16,bb=q&65535;
                const int a1=h[aa],b1=h[bb],c1=h[i],d1=h[j];
                Bits b;
                for(int l=0;l<D;l++)b.w[l]=z[a1].w[l]^z[b1].w[l]^z[c1].w[l]^z[d1].w[l];
                int projected=-1;
                if(debug){
                    if(!((aa==M||aa<bb)&&bb<L&&j>=L&&(i==M+1||i<j)))throw logic_error("bad record");
                    if(size&&((key[aa]^key[bb])!=U(pos)))throw logic_error("bad address");
                    projected=4-(aa==M)-(i==M+1);
                    for(int l=0;l<(t+63)/64;l++)projected+=pop(a[a1].w[l]^a[b1].w[l]^a[c1].w[l]^a[d1].w[l]);
                }
                visit(b,projected);
                ++passed;
            };
            filled+=size;
            if(single){
                if(!size){code=(M<<16);++miss;}
                for(int u=0;u<8;u++){
                    int d=pop(x^val[pos].x[u])+int(u>=size)*66;
                    if(d<least){least=d;code=id[pos][u];}
                }
                inspect(code);
            }else{
                unsigned eligible=0;
#if defined(__AVX512VPOPCNTDQ__) && !defined(SCALAR)
                __m512i diff=_mm512_xor_si512(_mm512_set1_epi64(x),_mm512_load_si512(val[pos].x));
                eligible=_mm512_cmple_epu64_mask(_mm512_popcnt_epi64(diff),_mm512_set1_epi64(threshold));
#else
                for(unsigned u=0;u<8;u++)eligible|=unsigned(pop(x^val[pos].x[u])<=threshold)<<u;
#endif
                eligible&=(1u<<size)-1;
                while(eligible){
                    unsigned u=__builtin_ctz(eligible);eligible&=eligible-1;
                    inspect(id[pos][u]);
                }
            }
        }
        asked+=bin(M-L+1);
    }
};
