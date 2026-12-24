// Compare equal-cardinality neighbourhoods of a binary address.
// All basis operations and all full word checks are those of fair.cpp.
#include "neighbase.hpp"
#include "quotalaw.hpp"
struct Bundle: Matched {
    using Matched::Matched;
    int family=0,chunklog=3,scans=1;
    // Equal nonzero generator columns give identical bits of every codeword.
    // Keep one movable coordinate from each class. The objective and H never change.
    int scheme=0,intensity=0,live=0,classes=0,heavy=0,zeros=0,rwidth=0,nfixed=0;
    int label[N]{},mult[N+1]{},mobile[N]{};
    bool fixedrow[N]{};
    mt19937_64 setup_rng;
    long long changes=0,proposed=0,excess=0,over=0;
    uint64_t prob[N+1]{};
    void detect(){
        if(!scheme){rwidth=live=r;return;}
        using col=array<U,8>;
        vector<col> g(n,col{});
        for(int i=0;i<k;i++){
            g[f[i]][i>>6]|=1ULL<<(i&63);
            for(int j=0;j<r;j++)if(a[i].at(j))g[p[j]][i>>6]|=1ULL<<(i&63);
        }
        vector<int> h(n);iota(h.begin(),h.end(),0);
        sort(h.begin(),h.end(),[&](int i,int j){return g[i]<g[j];});
        int old=-1;
        for(int x:h){
            if(g[x]==col{}){label[x]=0;zeros++;continue;}
            if(old<0||g[old]!=g[x])classes++;
            old=x;label[x]=classes;mult[classes]++;
        }
        for(int z=1;z<=classes;z++)heavy+=mult[z]>=2;
        if(classes<k)throw logic_error("inconsistent classes");
        live=classes-k;rwidth=scheme==4||scheme==6?r:live;
        if(rwidth<width+64)rwidth=r;
        for(int x=1;x<=n;x++)prob[x]=U(ldexp(exp(-.01*intensity*x),63));
        setup_rng=windows;setup_rng.discard(123);
    }
    template<int D> inline void pivot(int i,int j){
        if(!a[i].at(j))throw logic_error("illegal move");
        Bits t=a[i];t.flip(j);
        const U bit=U(1)<<(j&63);
        for(int b=0;b<k;b++){
            U q=U(0)-U((a[b].w[j>>6]&bit)!=0);
            for(int l=0;l<D;l++)a[b].w[l]^=t.w[l]&q;
        }
        a[i]=t;a[i].flip(j);swap(f[i],p[j]);swaps++;
    }
    vector<int> histogram,want,group_list;
    vector<vector<int>> qr,qc;
    long long schedule_count=0,missed=0,overlap=0,obligatory=0,marks=0;
    double lambda=0.,ratio_quota=0.,mean_word=0.;
    vector<double> rates;
    vector<vector<long double>> completions;
    vector<int> types;
    mt19937_64 policy_rng;
    vector<int> uniform_composition(){
        // Uniform on feasible integer count vectors, to rounding of the PRNG draw.
        vector<int> picked(n+1);int left=k;
        for(int i=0;i<int(types.size());i++){
            int j=types[i],end=min(histogram[j],left);
            long double x=generate_canonical<long double,64>(policy_rng)*completions[i][left];
            int last=-1;
            for(int t=0;t<=end;t++){
                long double ways=completions[i+1][left-t];
                if(ways<=0)continue;
                last=t;
                if(x<ways)break;
                x-=ways;
            }
            if(last<0)throw logic_error("infeasible quota");
            picked[j]=last;left-=last;
        }
        if(left)throw logic_error("inconsistent quota");
        return picked;
    }
    void configure_alloc(){
        if(scheme<8)return;
        histogram.assign(n+1,0);
        for(int i=1;i<=classes;i++)histogram[mult[i]]++;
        allocation::Law law(histogram,k,scheme,intensity);
        lambda=law.lambda;ratio_quota=law.scale;mean_word=law.delta;
        want=law.q;types=law.active;
        mt19937_64 origin=setup_rng;
        setup_rng.seed(origin()^0x8097D1E251B7BEA9ULL);
        policy_rng.seed(origin()^0xE044A7BB34DA34C1ULL);
        if(scheme==15||scheme==18){
            int d=int(types.size());
            completions.assign(d+1,vector<long double>(k+1));
            completions[d][0]=1;
            for(int i=d-1;i>=0;i--)for(int s=0;s<=k;s++)
                for(int t=0;t<=min(s,histogram[types[i]]);t++)
                    completions[i][s]+=completions[i+1][s-t];
        }
        rates.resize(n+1);
        qr.resize(n+1);qc.resize(n+1);
        for(int j:law.active){
            rates[j]=law.leave[j]>0.?max(0.,-log(law.leave[j]/histogram[j])):100.;
            cout<<"F quota "<<j<<" "<<histogram[j]<<" "<<want[j]<<" "<<law.prob[j]<<" "<<law.leave[j]<<char(10);
        }
    }
    template<int D>void arrange_quota(){
        vector<int> order,fillers,rows(classes+1,-1),cols(classes+1,-1);
        for(int i=0;i<k;i++)rows[label[f[i]]]=i;
        for(int i=0;i<live;i++)cols[label[p[i]]]=i;
        for(int j=1;j<=classes;j++)
            for(int t=0;t<(scheme==10?mult[j]:1);t++)order.push_back(j);
        shuffle(order.begin(),order.end(),setup_rng);
        bool exact=false;
        vector<int> target=want;
        if(scheme==10){
            vector<int> mark(classes+1);int c=0;
            for(int j:order)if(!mark[j]++)order[c++]=j;
            order.resize(c);
        }else if(scheme==11){
            stable_sort(order.begin(),order.end(),[&](int i,int j){return mult[i]>mult[j];});
        }else if(scheme==16||scheme==17){
            vector<double> arrival(classes+1);
            for(int g:order){
                double r=scheme==16?rates[mult[g]]:pow(double(mult[g]),intensity*.01);
                arrival[g]=r>0.?exponential_distribution<double>(r)(policy_rng):numeric_limits<double>::infinity();
            }
            stable_sort(order.begin(),order.end(),[&](int i,int j){return arrival[i]<arrival[j];});
        }else if(scheme!=9){
            exact=true;
            if(scheme==15||(scheme==18&&policy_rng()%100<intensity*1ULL))target=uniform_composition();
            vector<int> take=target;int c=0;
            for(int g:order){
                if(take[mult[g]]>0){--take[mult[g]];order[c++]=g;}
                else fillers.push_back(g);
            }
            if(c!=k)throw logic_error("incomplete quota");
            order.resize(c);order.insert(order.end(),fillers.begin(),fillers.end());
        }
        // Greedily insert requested representatives. A dependent choice can
        // only be skipped when it is already in the span of earlier choices.
        if(int(order.size())!=classes)throw logic_error("incomplete order");
        int got=0,nat=0;
        vector<int> list(k);iota(list.begin(),list.end(),0);
        shuffle(list.begin(),list.end(),setup_rng);
        for(int z=0;z<classes&&got<k;z++){
            int g=order[z],i=rows[g];
            if(i<0){
                int j=cols[g];if(j<0)throw logic_error("missing class");
                for(int v:list)if(!fixedrow[v]&&a[v].at(j)){
                    int h=label[f[v]];pivot<D>(v,j);
                    cols[h]=j;rows[h]=-1;cols[g]=-1;rows[g]=v;i=v;break;
                }
            }
            if(i>=0){
                if(fixedrow[i])throw logic_error("repeated class");
                fixedrow[i]=true;++got;nat+=z<k;
            }
        }
        if(got!=k)throw logic_error("missing basis");
        ++schedule_count;missed+=nat<k;overlap+=nat;
        fill(fixedrow,fixedrow+k,false);
        for(auto&v:qr)v.clear();
        for(auto&v:qc)v.clear();
        for(int i=0;i<k;i++){
            int c=mult[label[f[i]]];qr[c].push_back(i);marks+=c>1;
        }
        for(int j=0;j<live;j++)qc[mult[label[p[j]]]].push_back(j);
        group_list.clear();
        for(int j=1;j<=n;j++){
            if(nat==k&&exact&&int(qr[j].size())!=target[j])throw logic_error("wrong quota");
            int m=min(qr[j].size(),qc[j].size());
            while(m-->0)group_list.push_back(j);
        }
        // A singleton sweep starts every round, also after rank repair.
        singles_pairs(false);
        obligatory+=k;
    }
    template<int D>inline void move_alloc(){
        if(group_list.empty()){
            // Some allocations forbid all composition-preserving exchanges.
            // Only independent full-support restarts give a fixed-code guarantee.
            return;
        }
        for(int t=0;t<steps;t++)for(int s=0;s<32;s++){
            int c=group_list[moves()%group_list.size()];
            int i=qr[c][moves()%qr[c].size()],j=qc[c][moves()%qc[c].size()];
            proposed++;
            if(!a[i].at(j))continue;
            if(check&&(mult[label[f[i]]]!=c||mult[label[p[j]]]!=c))throw logic_error("drift");
            pivot<D>(i,j);changes++;break;
        }
    }

    template<int D> void synchronize(){
        int seen[N+1]{};seen[0]=1;
        for(int i=0;i<k;i++){
            if(seen[label[f[i]]])throw logic_error("repeated information bit");
            seen[label[f[i]]]=1;
        }
        int j=0;
        for(int q=0;q<r;q++){
            int t=label[p[q]];if(seen[t])continue;
            seen[t]=1;
            if(q>j){
                for(int i=0;i<k;i++)if(a[i].at(q)!=a[i].at(j)){a[i].flip(q);a[i].flip(j);}
                swap(p[j],p[q]);
            }
            j++;
        }
        if(j!=live)throw logic_error("residual size mismatch");
        vector<int> list(k);iota(list.begin(),list.end(),0);
        shuffle(list.begin(),list.end(),setup_rng);
        nfixed=0;fill(fixedrow,fixedrow+k,false);
        int target=min(k-12,(min(k,heavy)*intensity+50)/100);
        if(scheme==2||scheme==4||scheme==5){
            vector<int> rows(classes+1,-1),cols(classes+1,-1),ranked;
            for(int i=0;i<k;i++)rows[label[f[i]]]=i;
            for(int i=0;i<live;i++)cols[label[p[i]]]=i;
            for(int g=1;g<=classes;g++)if(mult[g]>=2)ranked.push_back(g);
            shuffle(ranked.begin(),ranked.end(),setup_rng);
            if(scheme!=5)stable_sort(ranked.begin(),ranked.end(),[&](int i,int j){return mult[i]>mult[j];});
            for(int g:ranked){
                if(nfixed>=target)break;
                int t=rows[g];
                if(t<0){
                    int q=cols[g];
                    if(q<0)throw logic_error("missing representative");
                    for(int i:list)if(!fixedrow[i]&&a[i].at(q)){
                        int u=label[f[i]];pivot<D>(i,q);t=i;
                        rows[u]=-1;cols[u]=q;rows[g]=t;cols[g]=-1;
                        break;
                    }
                }
                if(t>=0){fixedrow[t]=true;nfixed++;}
            }
        }
        if(scheme==3){
            for(int i:list)if(nfixed<target){fixedrow[i]=true;nfixed++;}
        }
        if(scheme>=8)arrange_quota<D>();
        int count=0;for(int i=0;i<k;i++)if(!fixedrow[i])mobile[count++]=i;
        if(count!=k-nfixed||count<1)throw logic_error("mobile size");
        iota(samplemap,samplemap+r,0);
        if(scheme==4||scheme==6){
            // Mix all residual positions only for sampling. Updating the basis
            // still uses the first 'live' positions through an external map.
            mt19937_64 randomizer=setup_rng;
            int init[N];iota(init,init+r,0);
            for(int q=r-1;q>0;q--){
                int y=randomizer()%(q+1);
                for(int i=0;i<k;i++)if(a[i].at(q)!=a[i].at(y)){a[i].flip(q);a[i].flip(y);}
                swap(p[q],p[y]);swap(init[q],init[y]);
            }
            for(int q=0;q<r;q++)samplemap[init[q]]=q;
        }
        if(check)validate_basis();
    }
    int samplemap[N]{};
    template<int D> inline void advance_bundle(){
        if(!scheme){advance_b<D>();return;}
        if(!bases||bases%restartEvery==0){
            if(bases)restart();
            synchronize<D>();
        }
        if(bases%restartEvery||!bases){
            if(scheme>=8)move_alloc<D>();
            else if(scheme==7){
                for(int t=0;t<2*steps&&live;t++){
                    int i=moves()%k,j=samplemap[moves()%live];U coin=moves()>>1;proposed++;
                    if(!a[i].at(j))continue;
                    int loss=mult[label[f[i]]]-mult[label[p[j]]];
                    if(loss>0&&coin>=prob[loss])continue;
                    pivot<D>(i,j);changes++;
                }
            }else{
                for(int t=0;t<steps&&live;t++)for(int d=0;d<32;d++){
                    int i=mobile[moves()%(k-nfixed)],j=samplemap[moves()%live];proposed++;
                    if(!a[i].at(j))continue;
                    pivot<D>(i,j);changes++;break;
                }
            }
        }
        if(check){
            bool seen[N+1]{};seen[0]=true;
            for(int i=0;i<k+live;i++){
                int z=label[i<k?f[i]:p[samplemap[i-k]]];
                if(seen[z])throw logic_error("duplicate active column");
                seen[z]=true;
            }
        }
        if(!(bases&63)){
            for(int i=0;i<k;i++){int w=mult[label[f[i]]];excess+=w-1;over+=w>1;}
        }
        ++bases;
    }
    template<int K> inline void sample_active(){
        int off=windows()%max(1,rwidth-width-63);
        for(int i=0;i<k;i++){
            index[i]=a[i].slice(off)&mask;sig[i]=a[i].slice(off+width);
        }
        if(check){
            for(int i=0;i<k;i++)hash(path,f[i]);
            validate_basis();
            for(int i=0;i<k;i++){
                hash(path,f[i]);for(int b=0;b<(r+63)/64;b++)hash(path,a[i].w[b]);
            }
            for(int j=0;j<r;j++)hash(path,p[j]);
        }
    }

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
            advance_bundle<D>();sample_active<K>();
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
        opt>>nm>>scheme>>intensity>>pad>>family>>way>>chunklog>>tau>>fifo>>keep>>ratio>>split>>steps;
        if(!opt||nm!="w"||scheme<0||scheme>18||intensity<0||intensity>800||pad<0||pad>3||k<12||k>512||r<80||r>1024||family<0||family>2||way<3||way>6||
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
        patterns();singles_pairs();detect();configure_alloc();
        end_time=limit;
        if(getenv("FLOOR_WORK")&&budget_bases==numeric_limits<long long>::max()){
            const long long chunk=64LL*bin(k-k/2);
            fast_goal=100000000;
            base_goal=4*((fast_goal+chunk-1)/chunk);
            full_goal=checks+25000;limit+=100.;
        }
        restartEvery=2048;
        if(getenv("MIX_EVERY"))restartEvery=stoi(getenv("MIX_EVERY"));
        if(restartEvery<1)throw logic_error("restart period");
        memset(table,0,sizeof(table));memset(ids,0,sizeof(ids));
        if(r<=128)dispatch<2>();else if(r<=256)dispatch<4>();else if(r<=512)dispatch<8>();else dispatch<16>();
        if((bases<base_goal||quick<fast_goal||checks<full_goal)&&best>1)
            throw logic_error("work incomplete");
        if(checks!=obligatory+1LL*k*(k+1)/2+grades[2]+grades[3]+grades[4])throw logic_error("support counts");
        if((pad<3&&grades[2])||(!pad&&grades[3]))throw logic_error("unexpected grade");
        stats();
        cout<<"F laws "<<lambda<<" "<<ratio_quota<<" "<<mean_word<<" "<<schedule_count<<" "<<missed<<" "<<overlap<<" "<<obligatory<<" "<<marks<<" "<<restartEvery<<char(10);
        cout<<"F label "<<scheme<<" "<<intensity<<" "<<classes<<" "<<heavy<<" "<<zeros<<" "<<live<<" "<<rwidth<<" "<<nfixed
            <<" "<<changes<<" "<<proposed<<" "<<excess<<" "<<over<<char(10);
        cout<<"F grade "<<pad<<" "<<grades[2]<<" "<<grades[3]<<" "<<grades[4]<<char(10);
        cout<<"F goals "<<base_goal<<" "<<fast_goal<<" "<<full_goal<<" "<<end_time<<char(10);
        cout<<"F m "<<path<<" "<<trace<<" "<<valid<<" "<<tau<<" "<<B<<" "<<L<<" "<<actual<<char(10);
        cout<<"F addr "<<width-chunklog<<" "<<scans;
        for(int j=0;j<scans;j++)cout<<" "<<(offsets[j]>>chunklog);
        cout<<char(10);
    }
};
#ifndef BUNDLE_LIBRARY
int main(int argc,char**argv){
    try{
        if(argc<5)throw runtime_error("neigh H method seed seconds [origin] [rounds]");
        double start=argc>=6&&stod(argv[5])!=0?stod(argv[5]):now();cout<<setprecision(12);
        auto s=make_unique<Bundle>(argv[1],stoull(argv[3]),start,stod(argv[4]));
        if(argc>=7&&stoll(argv[6]))s->budget_bases=stoll(argv[6]);
        if(string(argv[2]).substr(0,2)=="m-")s->go(argv[2]);else s->start_search(argv[2]);
    }catch(const exception&e){cerr<<e.what()<<endl;return 2;}return 0;
}
#endif
