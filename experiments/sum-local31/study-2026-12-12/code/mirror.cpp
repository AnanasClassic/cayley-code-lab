// Compare a codeword and its translates by one or both omitted unit messages.
// A unit message is chosen first. Its residual specifies disjoint hard and soft
// positions, so one signature distance gives both tests for a fresh record.
#define BLEND_LIBRARY
#include "blendmeter.cpp"
#if defined(__BMI2__)
#include <immintrin.h>
#endif
struct Mirror: Blend{
    using Blend::Blend;
    int dims=0,use=0,margin=0,minimum=0;
    int anti=0,scorebits=0,low=0,high=0,cut[65]{},red[65]{};
    long long tiers[3]{},covered=0,hit[4]{},hist[7]{},highcalls=0;
    struct Collect{
        int pos[8]{},shift[8]{};U mask[8]{};int count=0,take=0;
        void feed(int i,U v,int limit){
            if(!v||take>=limit)return;
            pos[count]=i;mask[count]=v;shift[count++]=take;
            take+=pop(v);
        }
        static inline U extract(U x,U m){
#if defined(__BMI2__)
            return _pext_u64(x,m);
#else
            U a=0;
            for(U bit=1;m;m&=m-1,bit<<=1)if(x&(m&-m))a|=bit;
            return a;
#endif
        }
        inline U read(const Bits&x)const{
            U v=0;
            for(int j=0;j<count;j++)v|=extract(x.w[pos[j]],mask[j])<<shift[j];
            return v;
        }
    };
    void observe(){
        const int M=(r+63)/64;int start=windows()%M,side=k-1;
        Collect on,off,both,neither;
        for(int j=0;j<M;j++){
            int u=(start+j)%M;U valid=~U(0);if(u==M-1&&(r&63))valid>>=64-(r&63);
            U z=a[side].w[u];
            on.feed(u,z,64);off.feed(u,~z&valid,width);
            if(dims>1){
                U x=a[L-1].w[u];
                both.feed(u,z&x,64);neither.feed(u,~(z|x)&valid,width);
            }
        }
        if(dims>1&&both.take>=minimum&&neither.take>=width){anti=2;on=both;off=neither;}
        else if(on.take>=32&&off.take>=width)anti=1;
        else anti=0;
        if(!anti){
            int off=int(start)%(r-63-width);
            for(int i=0;i<k;i++){index[i]=a[i].slice(off)&mask;sig[i]=a[i].slice(off+width);}
            scorebits=64;
        }else{
            scorebits=min(64,on.take);
            for(int i=0;i<k;i++){index[i]=off.read(a[i])&mask;sig[i]=on.read(a[i]);}
            if(check){
                for(int q=0;q<anti;q++){
                    int i=q?L-1:k-1;
                    if(index[i]||pop(sig[i])!=scorebits)throw logic_error("inconsistent translation");
                }
            }
        }
        low=cut[scorebits];high=scorebits-red[scorebits];
        if(low>=high)throw logic_error("overlapping tails");
        if(check){
            validate_basis();
            for(int i=0;i<k;i++){
                hash(path,f[i]);for(int w=0;w<(r+63)/64;w++)hash(path,a[i].w[w]);
            }
            for(int j=0;j<r;j++)hash(path,p[j]);
        }
    }
    template<int D>inline void evaluate(int id,int i,int j,int ab,int h){
        int p0=rowid[id>>8],p1=rowid[id&255],p2=rowid[i],p3=rowid[j];
        int A=(ab&1)?k-1:k,B=(ab&2)?L-1:k;
        const int d=4-int(p0==k)-int(p2==k)+__builtin_popcount(ab);
        checks++;hist[d]++;hit[ab]++;highcalls+=h;
        if(check){
            if(!(0<=(id&255)&&(id&255)<(id>>8)&&(id>>8)<L&&L<=j&&j<i&&i<k))throw logic_error("record");
            hash(trace,((U(i)<<32)|(U(j)<<16)|U(id))^U(bases)^(U(ab)<<58));
        }
        int w=d;
        for(int t=0;t<D;t++){
            U v=a[p0].w[t]^a[p1].w[t]^a[p2].w[t]^a[p3].w[t];
            w+=pop(v^a[A].w[t]^a[B].w[t]);
        }
        if(w<best||w<=tie_limit){
            int selected[6],c=0;
            for(int pos:{p0,p1,p2,p3,A,B})if(pos!=k)selected[c++]=pos;
            if(c!=d)throw logic_error("information weight");
            Bits z;for(int u=0;u<c;u++)z.add(a[selected[u]]);
            output(z,d,selected,w);
            cout<<"F nav "<<bases<<" "<<checks<<" "<<i<<" "<<j<<" "<<((queries+bin(i-L)+j-L+1)<<way)
                <<" "<<ab<<" "<<anti<<char(10);
        }
    }
    template<int D,bool T>inline void handle(int slot,int i,int j,U value){
        int id=ids[slot];if(!id)return;
        if(T&&pop(table[slot]^value)>low){
            evaluate<D>(id,i,j,1,1);
            if(anti==2&&use>=2)evaluate<D>(id,i,j,2,1);
        }else{
            evaluate<D>(id,i,j,0,0);
            if(T&&anti==2&&use>=3)evaluate<D>(id,i,j,3,0);
        }
    }
    template<int D,int K,int P,bool T>inline void apply_tail(){
#if defined(__AVX512VPOPCNTDQ__) && !defined(SCALAR)
        const __m512i l=_mm512_set1_epi64(low);
        const __m512i delta=_mm512_set1_epi64(-(low+1));
        const __m512i mid=_mm512_set1_epi64(high-low-1);
#endif
        unsigned center=~unsigned(K-1);
        for(int i=L+1;i<k;i++){
            const U x=index[i],y=sig[i];
            for(int j=L;j<i;j++){
                const unsigned base=(x^index[j])&center;
                const U value=y^sig[j];
#if defined(__AVX512VPOPCNTDQ__) && !defined(SCALAR)
                __m512i rhs=_mm512_set1_epi64(value);
                U hits=0;
#pragma GCC unroll 16
                for(int b=0;b<K*P;b+=8){
                    unsigned start=base^offsets[b/K];
                    __m512i word=_mm512_load_si512(table+start+(b%K));
                    __m512i pc=_mm512_popcnt_epi64(_mm512_xor_si512(rhs,word));
                    if constexpr(T)
                        hits|=U(_mm512_cmp_epu64_mask(_mm512_add_epi64(pc,delta),mid,_MM_CMPINT_GE))<<b;
                    else hits|=U(_mm512_cmp_epu64_mask(pc,l,_MM_CMPINT_LE))<<b;
                }
                while(hits){
                    int t=__builtin_ctzll(hits);hits&=hits-1;
                    handle<D,T>((base^offsets[t/K])+(t%K),i,j,value);
                }
#else
                for(int b=0;b<P;b++){
                    unsigned start=base^offsets[b];
                    for(int t=0;t<K;t++){
                        int d=pop(value^table[start+t]);
                        if(__builtin_expect(d<=low||(T&&d>=high),0))
                            handle<D,T>(start+t,i,j,value);
                    }
                }
#endif
            }
        }
    }
    template<int D,int K,int P>void series(){
        while((elapsed()<end_time||bases<base_goal||quick<fast_goal||checks<full_goal)
                 &&bases<budget_bases&&best>1){
            advance_b<D>();
            if(!dims){prepare<K>();scorebits=64;low=tau;high=65;anti=0;}
            else observe();
            covered+=scorebits;tiers[anti]++;
            index[L-1]=sig[L-1]=index[k-1]=sig[k-1]=0;
            fill_list<K,false,true>();
            if(check)for(int i=0;i<B;i++)valid+=bool(ids[i]);
            if(anti&&use)apply_tail<D,K,P,true>();else apply_tail<D,K,P,false>();
            inserts+=bin(L);queries+=bin(k-L);quick+=1LL*K*P*bin(k-L);
        }
    }
    template<int D>void dispatch_m(){
        if(chunklog==way){
            if(way==3)series<D,8,1>();else if(way==4)series<D,16,1>();
            else if(way==5)series<D,32,1>();else if(way==6)series<D,64,1>();
            else throw logic_error("group size");
        }else if(chunklog==3&&way==5)series<D,8,4>();
        else if(chunklog==3&&way==6)series<D,8,8>();
        else throw logic_error("probe layout");
    }
    void run_m(string desc){
        replace(desc.begin(),desc.end(),'-',' ');
        istringstream opt(desc);string nm;
        opt>>nm>>dims>>use>>margin>>minimum>>pad>>family>>way>>chunklog>>tau>>fifo>>keep>>ratio>>split>>steps;
        if(!opt||nm!="y"||dims<0||dims>2||use<0||use>3||margin<0||margin>8||minimum<32||minimum>64||
           pad!=3||k<12||k>512||r<80||r>512||family<0||family>1||way<3||way>6||
           chunklog<3||chunklog>way||(chunklog!=way&&family!=1)||tau<13||tau>25||fifo!=1||
           (unsigned)keep>1||ratio<10||ratio>800||steps<1||steps>512||split<15||split>85)
            throw logic_error("bad mirror settings");
        sample=1;softbits=actual=64;
        width=clamp(int(round(log2(max(1,bin(min(256,k*split/100)))*ratio/100.))),6,16);
        choose(way);scans=1<<(way-chunklog);
        if(L<2||k-L<2)throw runtime_error("halves too small");
        a[k]=Bits{};rowid[L-1]=rowid[k-1]=k;
        patterns();singles_pairs();
        for(int p=32;p<=64;p++){
            cut[p]=max(0,int(round((p-1)*.5+(tau-31.5)*sqrt(p/64.))));
            red[p]=max(0,cut[p]-margin);
        }
        end_time=limit;
        if(getenv("FLOOR_WORK")&&budget_bases==numeric_limits<long long>::max()){
            const long long chunk=64LL*bin(k-k/2);
            fast_goal=400000000;
            base_goal=4*((fast_goal+chunk-1)/chunk);
            full_goal=checks+200000;limit+=100.;
        }
        restartEvery=2048;
        memset(table,0,sizeof(table));memset(ids,0,sizeof(ids));
        if(r<=128)dispatch_m<2>();else if(r<=256)dispatch_m<4>();else dispatch_m<8>();
        if((bases<base_goal||quick<fast_goal||checks<full_goal)&&best>1)throw logic_error("work incomplete");
        if(checks!=1LL*k*(k+1)/2+hist[2]+hist[3]+hist[4]+hist[5]+hist[6])throw logic_error("grade counts");
        if(highcalls!=hit[1]+hit[2]||hit[3]>hit[0]||hit[2]>hit[1])throw logic_error("tail counts");
        stats();
        cout<<"F tails "<<dims<<" "<<use<<" "<<margin<<" "<<minimum<<" "<<covered<<" "<<tiers[0]<<" "<<tiers[1]<<" "<<tiers[2]
            <<" "<<hit[0]<<" "<<hit[1]<<" "<<hit[2]<<" "<<hit[3]<<char(10);
        cout<<"F grade "<<pad<<" "<<hist[2]<<" "<<hist[3]<<" "<<hist[4]<<" "<<hist[5]<<" "<<hist[6]<<char(10);
        cout<<"F goals "<<base_goal<<" "<<fast_goal<<" "<<full_goal<<" "<<end_time<<char(10);
        cout<<"F m "<<path<<" "<<trace<<" "<<valid<<" "<<tau<<" "<<B<<" "<<L<<" "<<actual<<char(10);
        cout<<"F addr "<<width-chunklog<<" "<<scans;
        for(int j=0;j<scans;j++)cout<<" "<<(offsets[j]>>chunklog);
        cout<<char(10);
    }
};
#ifndef MIRROR_LIBRARY
int main(int argc,char**argv){
    try{
        if(argc<5)throw runtime_error("mirror H method seed seconds [origin] [rounds]");
        double start=argc>=6&&stod(argv[5])!=0?stod(argv[5]):now();cout<<setprecision(12);
        auto s=make_unique<Mirror>(argv[1],stoull(argv[3]),start,stod(argv[4]));
        if(argc>=7&&stoll(argv[6]))s->budget_bases=stoll(argv[6]);
        s->run_m(argv[2]);
    }catch(const exception&e){cerr<<e.what()<<endl;return 2;}return 0;
}
#endif
