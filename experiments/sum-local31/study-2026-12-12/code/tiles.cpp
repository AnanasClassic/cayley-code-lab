// Joint minimization over a subspace of omitted information rows.
// The soft indices are partitioned by the omitted rows' incidence patterns.
#define MIRROR_LIBRARY
#include "mirror.cpp"
struct Tiles:Mirror{
    using Mirror::Mirror;
    int first=0,second=0,freeRow[4]{},q=0,fold=0,bits=0,len[4]{},center[4]{},tot=0;
    U packedCenter=0,blockMask[4]{};
    Bits translation[16];
    long long sizes[5]{},grade[9]{},switched[5]{},missing=0;
    inline static U ones(int x){return x>=64?~U(0):(U(1)<<x)-1;}
    template<int D,int J>bool gather(int active,int start){
        constexpr int S=64/J;
        Collect pos[5];
        int hard=width-chunklog;
        int n=(r+63)/64;int zeroSlots=S*(J-active);
        for(int j=0;j<n;j++){
            int u=(start+j)%n;
            U valid=ones(r-64*u);
            U z=valid,unit[4]{};
            for(int t=0;t<active;t++){
                U c=a[freeRow[t]].w[u];
                for(int l=0;l<t;l++)unit[l]&=~c;
                unit[t]=z&c;z&=~c;
            }
            pos[4].feed(u,z,hard+zeroSlots);
            for(int t=0;t<active;t++)pos[t].feed(u,unit[t],S);
        }
        if(pos[4].take<hard)return false;
        int rem=pos[4].take-hard;
        bits=0;
        for(int t=0;t<J;t++){
            if(t<active){
                int b=min(S,pos[t].take);
                if((b+margin)&1)--b;
                if(b<6)return false;
                len[t]=b;
            }else{
                len[t]=min(S,rem);rem-=len[t];
            }
            bits+=len[t];
        }
        if(bits<minimum)return false;
        U ctl=ones(bits);
        if constexpr(J>1){
            ctl=0;
            for(int i=active;i<J;i++)ctl|=ones(len[i])<<((i-active)*S);
        }
        for(int i=0;i<k;i++){
            U v=pos[4].read(a[i]);
            index[i]=(v&ones(hard))<<chunklog;
            U y=0;
            if constexpr(J>1){
                if(active<J)y=((v>>hard)&ctl)<<(S*active);
            }
            for(int t=0;t<active;t++)y|=(pos[t].read(a[i])&ones(len[t]))<<(S*t);
            sig[i]=y;
        }
        if(check){
            for(int i=0;i<active;i++)if(index[freeRow[i]]||sig[freeRow[i]]!=(ones(len[i])<<(S*i)))
                throw logic_error("inconsistent group");
        }
        q=active;return true;
    }
    template<int D,int J>void observe_sections(){
        constexpr int S=64/J;
        U coin=windows();q=0;
        for(int t=dims;t>=1;t--)if(gather<D,J>(t,coin%((r+63)/64)))break;
        if(!q){
            int off=coin%(r-width-63);
            for(int i=0;i<k;i++){index[i]=a[i].slice(off)&mask;sig[i]=a[i].slice(off+width);}
            bits=64;
            for(int i=0;i<J;i++)len[i]=S;
        }
        fold=(use==0||use==4)?0:q;
        for(int b=1;b<(1<<fold);b++){
            const int z=__builtin_ctz(b);
            for(int j=0;j<D;j++)translation[b].w[j]=translation[b&(b-1)].w[j]^a[freeRow[z]].w[j];
        }
        tot=0;packedCenter=0;low=cut[bits];
        for(int t=0;t<J;t++){
            center[t]=(t<fold?(len[t]+margin)/2:len[t]);
            tot+=center[t];packedCenter|=U(center[t])<<(S*t);
            blockMask[t]=ones(len[t])<<(S*t);
        }
        if(tot<low)throw logic_error("invalid threshold");
        if(check){
            validate_basis();
            for(int i=0;i<k;i++){
                hash(path,f[i]);for(int w=0;w<(r+63)/64;w++)hash(path,a[i].w[w]);
            }
            for(int j=0;j<r;j++)hash(path,p[j]);
            for(int i=0;i<k;i++){hash(signature_path,index[i]);hash(signature_path,sig[i]);}
        }
        sizes[q]++;covered+=bits;
        sig[L-1]=index[L-1]=sig[k-1]=index[k-1]=0;
    }
    U signature_path=83359813;
    template<int D>inline void visit(int id,int i,int j,int ab){
        const int p0=rowid[id>>8],p1=rowid[id&255],p2=rowid[i],p3=rowid[j];
        const int cnt=4-int(p0==k)-int(p2==k),d=cnt+pop(ab);
        grade[d]++;switched[d-cnt]++;checks++;
        if(check){
            if(!(first<=(id&255)&&(id&255)<(id>>8)&&(id>>8)<L&&second<=j&&j<i&&i<k&&ab<(1<<fold)))
                throw logic_error("record");
            hash(trace,((U(i)<<32)|(U(j)<<16)|U(id))^U(bases)^(U(ab)<<58));
        }
        int w=d;
        for(int t=0;t<D;t++)w+=pop(a[p0].w[t]^a[p1].w[t]^a[p2].w[t]^a[p3].w[t]^translation[ab].w[t]);
        if(w<best||w<=tie_limit){
            int P[8],u=0;
            for(int v:{p0,p1,p2,p3})if(v!=k)P[u++]=v;
            for(unsigned x=ab;x;x&=x-1)P[u++]=freeRow[__builtin_ctz(x)];
            if(u!=d)throw logic_error("order");
            Bits z;for(int l=0;l<d;l++)z.add(a[P[l]]);
            output(z,d,P,w);
            if(w==best)cout<<"F nav "<<bases<<" "<<checks<<" "<<i<<" "<<j<<" "<<((queries+bin(i-second)+j-second+1)<<way)
                <<" "<<ab<<" "<<fold<<char(10);
        }
    }
    template<int J>inline int derive(U x)const{
        int ab=0;
        for(int t=0;t<fold;t++)if(pop(x&blockMask[t])>center[t])ab|=1<<t;
        return ab;
    }
    template<int J>inline int cost(U x)const{
        constexpr int S=64/J;
        int z=tot;
        for(int i=0;i<J;i++)z-=abs(center[i]-pop((x>>(S*i))&ones(S)));
        return z;
    }
    template<int D,int J>inline void respond(int slot,int i,int j,U value){
        int id=ids[slot];if(!id)return;
        U d=table[slot]^value;
        int ab=derive<J>(d);
        if(check){
            if(cost<J>(d)>low)throw logic_error("incorrect threshold");
            U z=d;
            for(int b=0;b<fold;b++)if((ab>>b)&1)z^=blockMask[b];
            if(pop(z)+margin*pop(ab)!=cost<J>(d))throw logic_error("nonminimal");
        }
        visit<D>(id,i,j,ab);
        if(use==2){
            for(int b=0;b<(1<<fold);b++)if(b!=ab){
                U z=d;for(int l=0;l<fold;l++)if((b>>l)&1)z^=blockMask[l];
                if(pop(z)+margin*pop(b)<=low)visit<D>(id,i,j,b);
            }
        }
    }
    template<int D,int J,int K,int P>inline void pass(){
#if defined(__AVX512VPOPCNTDQ__) && defined(__AVX512BITALG__) && !defined(SCALAR)
        const __m512i mid=_mm512_set1_epi64(packedCenter),test=_mm512_set1_epi64(tot-low);
#endif
        const unsigned fixed=~unsigned(K-1);
        for(int i=second+1;i<k;i++){
            const U x=index[i],y=sig[i];
            for(int j=second;j<i;j++){
                unsigned base=(x^index[j])&fixed;
                U value=y^sig[j];
#if defined(__AVX512VPOPCNTDQ__) && defined(__AVX512BITALG__) && !defined(SCALAR)
                __m512i rhs=_mm512_set1_epi64(value);
                U hits=0;
#pragma GCC unroll 16
                for(int b=0;b<K*P;b+=8){
                    unsigned start=base^offsets[b/K];
                    __m512i z=_mm512_xor_si512(rhs,_mm512_load_si512(table+start+(b%K)));
                    if constexpr(J==1)z=_mm512_popcnt_epi64(z);
                    else if constexpr(J==2)z=_mm512_popcnt_epi32(z);
                    else z=_mm512_popcnt_epi16(z);
                    __m512i score=_mm512_sad_epu8(z,mid);
                    hits|=U(_mm512_cmp_epu64_mask(score,test,_MM_CMPINT_GE))<<b;
                }
                while(hits){
                    int t=__builtin_ctzll(hits);hits&=hits-1;
                    respond<D,J>((base^offsets[t/K])+(t%K),i,j,value);
                }
#else
                for(int b=0;b<P;b++){
                    unsigned start=base^offsets[b];
                    for(int t=0;t<K;t++)if(__builtin_expect(cost<J>(value^table[start+t])<=low,0))
                        respond<D,J>(start+t,i,j,value);
                }
#endif
            }
        }
    }
    // A matched audit evaluates exactly one full word per query.
    // The rank test is shared and the fallback is the first legal pair.
    template<int D,int J>void top(){
        int K=1<<chunklog;
        for(int i=second+1;i<k;i++)for(int j=second;j<i;j++){
            unsigned base=(index[i]^index[j])&~unsigned(K-1);
            U value=sig[i]^sig[j];
            int bestcost=999,slot=-1;
            for(int b=0;b<scans;b++){
                int start=base^offsets[b];
                for(int t=0;t<K;t++){
                    int d=cost<J>(value^table[start+t]);
                    if(d<bestcost&&ids[start+t]){slot=start+t;bestcost=d;}
                }
            }
            if(slot<0){missing++;visit<D>(((first+1)<<8)|first,i,j,0);}
            else visit<D>(ids[slot],i,j,derive<J>(value^table[slot]));
        }
    }
    template<int D,int J,int K,int P>void loop(){
        while((elapsed()<end_time||bases<base_goal||quick<fast_goal||checks<full_goal)
                &&bases<budget_bases&&best>1){
            advance_b<D>();observe_sections<D,J>();
            memset(ids,0,B*sizeof(uint16_t));memset(curs,0,(B/K)*sizeof(uint16_t));
            for(int i=first+1;i<L;i++)for(int j=first;j<i;j++){
                unsigned a0=(index[i]^index[j])/K,slot=a0*K+(curs[a0]++&(K-1));
                table[slot]=sig[i]^sig[j];ids[slot]=(i<<8)|j;
            }
            if(check)for(int j=0;j<B;j++)valid+=bool(ids[j]);
            if(use==3||use==4)top<D,J>();else pass<D,J,K,P>();
            inserts+=bin(L-first);queries+=bin(k-second);quick+=1LL*K*P*bin(k-second);
        }
    }
    template<int D,int J>void kernel(){
        if(chunklog==way){
            if(way==3)loop<D,J,8,1>();else if(way==4)loop<D,J,16,1>();
            else if(way==5)loop<D,J,32,1>();else if(way==6)loop<D,J,64,1>();
            else throw logic_error("layout");
        }else if(chunklog==3&&way==5)loop<D,J,8,4>();
        else if(chunklog==3&&way==6)loop<D,J,8,8>();
        else throw logic_error("schedule");
    }
    template<int D>void dispatch_t(){
        if(dims<=1)kernel<D,1>();else if(dims==2)kernel<D,2>();else kernel<D,4>();
    }
    void run_t(string desc){
        replace(desc.begin(),desc.end(),'-',' ');
        istringstream opt(desc);string nm;
        opt>>nm>>dims>>use>>margin>>minimum>>pad>>family>>way>>chunklog>>tau>>fifo>>keep>>ratio>>split>>steps;
        if(!opt||nm!="j"||dims<0||dims>4||use<0||use>4||margin<0||margin>6||minimum<32||minimum>64||
           pad!=3||k<12||k>512||r<80||r>512||family<0||family>1||way<3||way>6||
           chunklog<3||chunklog>way||(chunklog!=way&&family!=1)||tau<13||tau>25||fifo!=1||
           keep||ratio<10||ratio>800||steps<1||steps>512||split<15||split>85)
            throw logic_error("bad subspace settings");
        sample=1;softbits=actual=64;
        width=clamp(int(round(log2(max(1,bin(min(256,k*split/100)))*ratio/100.))),6,16);
        choose(way);scans=1<<(way-chunklog);
        if(L<4||k-L<4)throw runtime_error("halves too small");
        first=dims>=4;second=L+(dims>=3);
        freeRow[0]=k-1;freeRow[1]=L-1;freeRow[2]=L;freeRow[3]=0;
        a[k]=Bits{};rowid[L-1]=rowid[k-1]=k;
        patterns();singles_pairs();
        for(int p=32;p<=64;p++)cut[p]=max(0,int(round((p-1)*.5+(tau-31.5)*sqrt(p/64.))));
        end_time=limit;
        if(getenv("FLOOR_WORK")&&budget_bases==numeric_limits<long long>::max()){
            const long long chunk=64LL*bin(k-k/2);
            fast_goal=200000000;
            base_goal=4*((fast_goal+chunk-1)/chunk);
            full_goal=checks+80000;limit+=120.;
            if(use>=3){base_goal=256;full_goal=checks;fast_goal=0;}
        }
        restartEvery=2048;
        memset(table,0,sizeof(table));memset(ids,0,sizeof(ids));
        if(r<=128)dispatch_t<2>();else if(r<=256)dispatch_t<4>();else dispatch_t<8>();
        if((bases<base_goal||quick<fast_goal||checks<full_goal)&&best>1)throw logic_error("work incomplete");
        if(checks!=1LL*k*(k+1)/2+accumulate(grade,grade+9,0LL)||checks!=1LL*k*(k+1)/2+accumulate(switched,switched+5,0LL))
            throw logic_error("grade counts");
        if(use>=3&&checks!=1LL*k*(k+1)/2+queries)throw logic_error("mismatched queries");
        stats();
        cout<<"F blocks "<<dims<<" "<<use<<" "<<margin<<" "<<minimum<<" "<<covered<<" "<<missing<<" "<<signature_path;
        for(long long v:sizes)cout<<" "<<v;
        for(long long v:switched)cout<<" "<<v;
        cout<<char(10)<<"F grade "<<pad;
        for(int i=2;i<=8;i++)cout<<" "<<grade[i];
        cout<<char(10)<<"F goals "<<base_goal<<" "<<fast_goal<<" "<<full_goal<<" "<<end_time<<char(10);
        cout<<"F m "<<path<<" "<<trace<<" "<<valid<<" "<<tau<<" "<<B<<" "<<L<<" "<<actual<<char(10);
        cout<<"F addr "<<width-chunklog<<" "<<scans;
        for(int j=0;j<scans;j++)cout<<" "<<(offsets[j]>>chunklog);
        cout<<char(10);
    }
};
#ifndef TILES_LIBRARY
int main(int argc,char**argv){
    try{
        if(argc<5)throw runtime_error("tiles H method seed seconds [origin] [rounds]");
        double start=argc>=6&&stod(argv[5])!=0?stod(argv[5]):now();cout<<setprecision(12);
        auto s=make_unique<Tiles>(argv[1],stoull(argv[3]),start,stod(argv[4]));
        if(argc>=7&&stoll(argv[6]))s->budget_bases=stoll(argv[6]);
        s->run_t(argv[2]);
    }catch(const exception&e){cerr<<e.what()<<endl;return 2;}return 0;
}
#endif
