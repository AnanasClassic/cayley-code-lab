// An optional projection for a sparse walk. Rows are in systematic coordinates.
// Mark a residual position if an even number of sampled rows need not vanish
// there (the sampled bits are not constant). Sampling is kept off the walk RNG.
bool toprule=false;long long fallback=0,floor_checks=0;U ranktrace=456789;
int slots=0,observe=0,padding=0,scorebits=64,population=0;
long long active_sum=0,fills=0,thin=0,hitgrades[5]{};
mt19937_64 observer;
alignas(64) U packedkey[N]{};
alignas(64) uint16_t ids[65536]{},curs[65536]{};
struct Segment{int block,pos;U mask;};
struct Gather{
    Segment field[40]{};
    int used=0,need;
    explicit Gather(int n):need(n){}
    void feed(int y,U&u){
        if(!u||!need)return;
        U z=u;
        int d=pop(z);
        if(d>need){
            int q=need;z=0;
            while(q--){z|=u&-u;u&=u-1;}
            d=need;
        }else u=0;
        field[used++]={y,d,z};need-=d;
    }
    void close(){
        if(need)throw logic_error("not enough bits");
        int shift=0;
        for(int i=0;i<used;i++){
            int t=field[i].pos;
            field[i].pos=shift;shift+=t;
        }
    }
    static inline U select(U v,U m){
#if defined(__BMI2__)
        return _pext_u64(v,m);
#else
        U x=0,e=1;
        while(m){if(v&(m&-m))x|=e;e<<=1;m&=m-1;}
        return x;
#endif
    }
    inline U operator()(const Bits&x)const{
        U v=0;
        for(int i=0;i<used;i++)v|=select(x.w[field[i].block],field[i].mask)<<field[i].pos;
        return v;
    }
};
void schedule(){
    int first=int(windows()%k);
    for(int j=0;j<k;j++){rowid[j]=first;if(++first==k)first=0;}
    U off=windows();
    if(padding&1)rowid[L-1]=k;
    if(padding&2)rowid[k-1]=k;
    if(!observe){
        int pos=off%(r-width-scorebits+1);
        for(int j=0;j<k;j++){
            auto&x=a[rowid[j]];
            packedkey[j]=x.slice(pos)&mask;
            sig[j]=x.slice(pos+width)&(~U(0)>>(64-scorebits));
        }
        active_sum+=r;
        return;
    }
    int w=(r+63)/64;U sample[16]{},remain[16]{};
    int start=off%w;
    int count=observe==1?0:observe==2||observe==5?8:observe==3?4:16;
    if(observe==1&&toprule)count=8;
    int q[16]{};for(int v=0;v<count;v++)q[v]=observer()%k;
    for(int h=0;h<w;h++){
        U z=0,m=~U(0);
        if(h+1==w&&r%64)m>>=64-r%64;
        for(int t=1;t<count;t++)z|=a[q[t]].w[h]^a[q[0]].w[h];
        if(!count)z=m;
        int v=pop(z&m);
        active_sum+=v;
        if(observe==5)z=~z;
        if(observe==1)z=m;
        sample[h]=m&z;remain[h]=m&~z;
    }
    Gather key(width),bits(scorebits);
    int h=start;
    for(int j=0;j<2*w&&bits.need;j++){
        U&x=j<w?sample[h]:remain[h];
        key.feed(h,x);bits.feed(h,x);
        if(++h==w)h=0;
        if(j+1==w&&bits.need)thin++;
    }
    key.close();bits.close();
    for(int j=0;j<k;j++){
        auto&v=a[rowid[j]];packedkey[j]=key(v);sig[j]=bits(v);
    }
}
template<int D> inline void account(int z,int i,int j){
    if(!z)throw logic_error("zero id");
    if(check&&(!(0<=(z&255)&&(z&255)<(z>>8)&&(z>>8)<L&&L<=j&&j<i&&i<k)))throw logic_error("index");
    int p0=rowid[z>>8],p1=rowid[z&255],p2=rowid[i],p3=rowid[j];
    const int d=4-int(p0==k)-int(p2==k);
    checks++;hitgrades[d]++;
    int w=d;
    for(int b=0;b<D;b++)w+=pop(a[p0].w[b]^a[p1].w[b]^a[p2].w[b]^a[p3].w[b]);
    if(w<best||w<=tie_limit){
        int ix[4],h=0;
        if(p0!=k)ix[h++]=p0;
        ix[h++]=p1;
        if(p2!=k)ix[h++]=p2;
        ix[h++]=p3;
        if(h!=d)throw logic_error("bad weight");
        Bits x=a[p0];x.add(a[p1]);x.add(a[p2]);x.add(a[p3]);
        output(x,d,ix,w);
    }
}
template<int D>inline void joined(int addr,int i,int j){
    int z=ids[addr];if(z)account<D>(z,i,j);
}
template<int D,int G,bool top=false>inline void stream(){
    constexpr int K=G==16?16:min(8,G);
    if constexpr(G>1)memset(curs,0,B/K*sizeof(uint16_t));
    memset(ids,0,B*sizeof(uint16_t));
    for(int i=1;i<L;i++){
        U x=packedkey[i],y=sig[i];
        for(int j=0;j<i;j++){
            unsigned s=x^packedkey[j];
            if constexpr(G>1)s=(s&~unsigned(K-1))+(curs[s/K]++&(K-1));
            ids[s]=(i<<8)|j;table[s]=y^sig[j];
        }
    }
    if(check)for(int j=0;j<B;j++)fills+=bool(ids[j]);
    int id=0,delta=0,M=bin(L);
    if constexpr(top){
        id=extra()%M;
        do{delta=1+int(extra()%(M-1));}while(gcd(delta,M)!=1);
        ranktrace=(ranktrace^U(id)) * 1099511628211ULL;ranktrace=(ranktrace^U(delta)) * 1099511628211ULL;ranktrace=(ranktrace^U(rowid[0]))*1099511628211ULL;
    }
    for(int i=L+1;i<k;i++){
        U x=packedkey[i],y=sig[i];
        for(int j=L;j<i;j++){
            unsigned s=(x^packedkey[j])&~unsigned(K-1);
            U z=y^sig[j];
            if constexpr(top){
                static_assert(G==8);
                unsigned best=~0u;
                for(int h=0;h<8;h++){
                    unsigned pc=pop(z^table[s+h]);
                    unsigned key=((ids[s+h]?pc:128u)<<3)|unsigned(h);
                    best=min(best,key);
                }
                int left=ids[s+(best&7)];
                fallback+=int(!left);
                if(!left)left=pairs[id];
                id+=delta;if(id>=M)id-=M;
                account<D>(left,i,j);
            }else if constexpr(G==1){
                if(__builtin_expect(pop(table[s]^z)<=tau,0))joined<D>(s,i,j);
            }else{
                U matches=0;
#if defined(__AVX512VPOPCNTDQ__) && !defined(SCALAR)
                __m512i v=_mm512_set1_epi64(z),lim=_mm512_set1_epi64(tau);
#pragma GCC unroll 8
                for(int h=0;h<G;h+=8){
                    unsigned pos=h/K?s^(K<<(h/K-1)):s;
                    auto diff=_mm512_xor_si512(v,_mm512_load_si512(table+pos+(h%K)));
                    auto hits=_mm512_cmp_epu64_mask(_mm512_popcnt_epi64(diff),lim,_MM_CMPINT_LE);
                    matches|=U(hits)<<h;
                }
#else
                for(int h=0;h<G;h++){
                    unsigned pos=h/K?s^(K<<(h/K-1)):s;
                    matches|=U(pop(z^table[pos+(h%K)])<=tau)<<h;
                }
#endif
                while(matches){
                    int h=__builtin_ctzll(matches);matches&=matches-1;
                    unsigned pos=h/K?s^(K<<(h/K-1)):s;
                    joined<D>(pos+(h%K),i,j);
                }
            }
        }
    }
    inserts+=bin(L);queries+=bin(k-L);quick+=1LL*G*bin(k-L);
}
template<int D>void batch(){
    if(!kind){
        if(!slots)projection<0>();
        else{
            schedule();
            if(toprule)stream<D,8,true>();
            else if(slots==1)stream<D,1>();
            else if(slots==8)stream<D,8>();
            else if(slots==16)stream<D,16>();
            else if(slots==32)stream<D,32>();
            else if(slots==64)stream<D,64>();
            else throw logic_error("slots");
        }
    }else if(kind==1)full<false>();
    else full<true>();
}
double density=-1.;int tune=100,cycle=2048;
void config(string &method,U seed){
    auto h=method.find('-',2);
    if(h==string::npos)return;
    string s=method.substr(h+1);method.resize(h);
    replace(s.begin(),s.end(),'-',' ');
    istringstream opt(s);
    int ratio,setting;
    opt>>slots>>observe>>padding>>setting>>ratio>>scorebits>>steps>>cycle>>tune;
    if(!opt||observe>5||observe<0||padding<0||padding>3||scorebits<32||
       scorebits>64||setting<1||setting>36||ratio<15||ratio>400||steps<1||
       steps>8192||cycle<1||tune>600||tune<5)throw logic_error("settings");
    tau=setting;restartEvery=cycle;
    if(slots){
        int lo=slots==64?10:slots==32?6:5;
        width=clamp(int(round(log2(max(1,bin(min(256,k/2)))*ratio/100.))),lo,min(16,r-scorebits));
        if(slots==64&&width<10)throw logic_error("address");
    }
    observer.seed(seed^14893667099391ULL);
    a[k]=Bits{};
}
void rescale(){
    for(int i=0;i<=SZ;i++)probs[i]=exp(-beta*double(tune)*i/(10000.*S));
}
void finish(){
    if(slots&&!kind&&checks!=1LL*k*(k+1)/2+hitgrades[2]+hitgrades[3]+hitgrades[4])throw logic_error("wrong count");
    cout<<"F mask "<<slots<<" "<<observe<<" "<<padding<<" "<<scorebits<<" "<<tau<<" "<<width<<" "<<steps<<" "<<restartEvery<<" "<<tune
        <<" "<<hitgrades[2]<<" "<<hitgrades[3]<<" "<<hitgrades[4]<<" "<<active_sum<<" "<<thin<<" "<<fills<<char(10);
}
