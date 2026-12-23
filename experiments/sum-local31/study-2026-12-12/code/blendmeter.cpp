// Compare equal-cardinality neighbourhoods of a binary address.
// All basis operations and all full word checks are those of fair.cpp.
#include "neighbase.hpp"
struct Blend: Matched {
    using Matched::Matched;
    int family=0,chunklog=3,scans=1;
    int pad=0;
    long long grades[5]{};
    // A selected half can reserve its final row for the identity of XOR.
    // The pair-loop lengths do not change. k denotes a zero row outside G.
    // The information weight of a surviving record is recovered exactly.
    template<int D> inline void joined(int addr,int i,int j){
        int z=ids[addr];if(!z)return;
        if(check){
            if(!(0<=(z&255)&&(z&255)<(z>>8)&&(z>>8)<L&&L<=j&&j<i&&i<k))throw logic_error("address");
            hash(trace,((U(i)<<32)|(U(j)<<16)|U(z))^U(bases));
        }
        int p0=rowid[z>>8],p1=rowid[z&255],p2=rowid[i],p3=rowid[j];
        const int d=4-int(p0==k)-int(p2==k);
        checks++;grades[d]++;
        int w=d;
        for(int b=0;b<D;b++)w+=pop(a[p0].w[b]^a[p1].w[b]^a[p2].w[b]^a[p3].w[b]);
        if(w<best||w<=tie_limit){
            int selected[4],h=0;
            if(p0!=k)selected[h++]=p0;
            selected[h++]=p1;
            if(p2!=k)selected[h++]=p2;
            selected[h++]=p3;
            if(h!=d)throw logic_error("wrong information weight");
            Bits z=a[p0];z.add(a[p1]);z.add(a[p2]);z.add(a[p3]);
            output(z,d,selected,w);
            // The whole query is charged. Every supported group divides 400000000.
            cout<<"F nav "<<bases<<" "<<checks<<" "<<i<<" "<<j<<" "<<((queries+bin(i-L)+j-L+1)<<way)<<char(10);
        }
    }
    alignas(64) uint32_t offsets[16]{};
    void patterns(){
        int h=width-chunklog;
        if(h<0||scans>(1<<h))throw logic_error("not enough addresses");
        vector<int> t(1<<h);
        iota(t.begin(),t.end(),0);
        if(family==1)stable_sort(t.begin(),t.end(),[](int a,int b){return __builtin_popcount(a)<__builtin_popcount(b);});
        if(family==2){
            // A linear subspace with the same number of slots but spaced-out generators.
            for(auto&u:t){
                int y=0,d=0;
                for(int s=0;s<h;s++)if((s&1)==0)y|=((u>>d++)&1)<<s;
                for(int s=1;s<h;s+=2)y|=((u>>d++)&1)<<s;
                u=y;
            }
        }
        for(int i=0;i<scans;i++)offsets[i]=uint32_t(t[i])<<chunklog;
    }
    template<int D,int K,int P>inline void stream(){
        static_assert(K*P<=64&&K*P>=8&&K>=4);
#if defined(__AVX512VPOPCNTDQ__) && !defined(SCALAR)
        const __m512i limit64=_mm512_set1_epi64(tau);
#endif
        unsigned center=~unsigned((family==0?K*P:K)-1);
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
                    __m512i word;
                    if constexpr(K>=8)word=_mm512_load_si512(table+start+(b%K));
                    else{
                        __m256i a=_mm256_load_si256((const __m256i*)(table+start));
                        __m256i c=_mm256_load_si256((const __m256i*)(table+(base^offsets[b/K+1])));
                        word=_mm512_inserti64x4(_mm512_castsi256_si512(a),c,1);
                    }
                    __m512i pc=_mm512_popcnt_epi64(_mm512_xor_si512(rhs,word));
                    hits|=U(_mm512_cmp_epu64_mask(pc,limit64,_MM_CMPINT_LE))<<b;
                }
                while(hits){
                    int t=__builtin_ctzll(hits);hits&=hits-1;
                    joined<D>((base^offsets[t/K])+(t%K),i,j);
                }
#else
                for(int b=0;b<P;b++){
                    unsigned start=base^offsets[b];
                    for(int t=0;t<K;t++)if(__builtin_expect(pop(value^table[start+t])<=tau,0))
                        joined<D>(start+t,i,j);
                }
#endif
            }
        }
    }
    template<int D,int K,int P>void search(){
        while((elapsed()<end_time||bases<base_goal||quick<fast_goal||checks<full_goal)
                 &&bases<budget_bases&&best>1){
            advance_b<D>();prepare<K>();
            if(pad&1)index[L-1]=sig[L-1]=0;
            if(pad&2)index[k-1]=sig[k-1]=0;
            if(fifo)fill_list<K,false,true>();else fill_list<K,false,false>();
            if(check)for(int i=0;i<B;i++)valid+=bool(ids[i]);
            stream<D,K,P>();
            inserts+=bin(L);queries+=bin(k-L);quick+=1LL*K*P*bin(k-L);
        }
    }
    template<int D>void dispatch(){
        if(chunklog==way){
            if(way==3)search<D,8,1>();
            else if(way==4)search<D,16,1>();
            else if(way==5)search<D,32,1>();
            else if(way==6)search<D,64,1>();
            else throw logic_error("single group size");
        }
        else if(chunklog==2&&way==4)search<D,4,4>();
        else if(chunklog==2&&way==5)search<D,4,8>();
        else if(chunklog==2&&way==6)search<D,4,16>();
        else if(chunklog==3&&way==5)search<D,8,4>();
        else if(chunklog==3&&way==6)search<D,8,8>();
        else if(chunklog==4&&way==6)search<D,16,4>();
        else throw logic_error("width combination");
    }
    void start_search(string desc){
        replace(desc.begin(),desc.end(),'-',' ');
        istringstream opt(desc);string nm;
        opt>>nm>>pad>>family>>way>>chunklog>>tau>>fifo>>keep>>ratio>>split>>steps;
        if(!opt||nm!="b"||pad<0||pad>3||k<12||k>512||r<80||r>512||family<0||family>2||way<3||way>6||
           chunklog<2||chunklog>way||way-chunklog>4||tau<1||tau>32||
           (unsigned)fifo>1||(unsigned)keep>1||ratio<10||ratio>800||steps<1||steps>512||split<15||split>85)
            throw logic_error("bad search settings");
        sample=1;softbits=actual=64;
        width=clamp(int(round(log2(max(1,bin(min(256,k*split/100)))*ratio/100.))),6,16);
        choose(way);scans=1<<(way-chunklog);
        if(L<2||k-L<2)throw runtime_error("halves too small");
        a[k]=Bits{};
        if(pad&1)rowid[L-1]=k;
        if(pad&2)rowid[k-1]=k;
        patterns();singles_pairs();
        end_time=limit;
        if(getenv("FLOOR_WORK")&&budget_bases==numeric_limits<long long>::max()){
            const long long chunk=64LL*bin(k-k/2);
            fast_goal=400000000;
            base_goal=4*((fast_goal+chunk-1)/chunk);
            full_goal=checks+200000;limit+=100.;
        }
        restartEvery=2048;
        memset(table,0,sizeof(table));memset(ids,0,sizeof(ids));
        if(r<=128)dispatch<2>();else if(r<=256)dispatch<4>();else dispatch<8>();
        if((bases<base_goal||quick<fast_goal||checks<full_goal)&&best>1)
            throw logic_error("work incomplete");
        if(checks!=1LL*k*(k+1)/2+grades[2]+grades[3]+grades[4])throw logic_error("support counts");
        if((pad<3&&grades[2])||(!pad&&grades[3]))throw logic_error("unexpected grade");
        stats();
        cout<<"F grade "<<pad<<" "<<grades[2]<<" "<<grades[3]<<" "<<grades[4]<<char(10);
        cout<<"F goals "<<base_goal<<" "<<fast_goal<<" "<<full_goal<<" "<<end_time<<char(10);
        cout<<"F m "<<path<<" "<<trace<<" "<<valid<<" "<<tau<<" "<<B<<" "<<L<<" "<<actual<<char(10);
        cout<<"F addr "<<width-chunklog<<" "<<scans;
        for(int j=0;j<scans;j++)cout<<" "<<(offsets[j]>>chunklog);
        cout<<char(10);
    }
};
#ifndef BLEND_LIBRARY
int main(int argc,char**argv){
    try{
        if(argc<5)throw runtime_error("neigh H method seed seconds [origin] [rounds]");
        double start=argc>=6&&stod(argv[5])!=0?stod(argv[5]):now();cout<<setprecision(12);
        auto s=make_unique<Blend>(argv[1],stoull(argv[3]),start,stod(argv[4]));
        if(argc>=7&&stoll(argv[6]))s->budget_bases=stoll(argv[6]);
        if(string(argv[2]).substr(0,2)=="m-")s->go(argv[2]);else s->start_search(argv[2]);
    }catch(const exception&e){cerr<<e.what()<<endl;return 2;}return 0;
}
#endif
