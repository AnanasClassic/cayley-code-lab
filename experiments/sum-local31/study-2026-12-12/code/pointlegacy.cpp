// Static priors on records for a random residual code with known local checks.
// Keep all information columns. Select whole records by their computable cost.
#define LOCKS_LIBRARY
// Search three nested subcodes obtained by fixing or sampling information
// coordinates determining a set of small local checks in the original code.
#define BLEND_LIBRARY
#include "blendmeter.cpp"
#include "localbasis.hpp"
struct Locks:Blend{
    using Blend::Blend;
    int k0=0,r0=0,live=0,trial_k=0,trial_r=0,freecount=0,keepfixed=0;
    int style=0,cap=100,fraction=100,rounds=20,small=10;
    Relations rel;
    Frozen pick;
    mt19937_64 setup;
    long long changes=0,prep=0,restarts=0;
    int mover[N]{},sampling[N]{};
    double buildtime=0.;
    template<int D> inline void pivot(int i,int j){
        if(!a[i].at(j))throw logic_error("pivot");
        Bits v=a[i];v.flip(j);
        for(int e=0;e<k;e++){
            U m=U(0)-U(a[e].at(j));
            for(int t=0;t<D;t++)a[e].w[t]^=v.w[t]&m;
        }
        a[i]=v;a[i].flip(j);swap(f[i],p[j]);swaps++;
    }
    void synchronize(){
        if(k!=k0||r!=r0)throw logic_error("initial dimensions");
        if(!style){freecount=k;live=r;return;}
        vector<int> order(k);iota(order.begin(),order.end(),0);
        shuffle(order.begin(),order.end(),setup);
        int row[N],residual[N];bool chosen[N]{};
        fill(row,row+n,-1);fill(residual,residual+n,-1);
        for(int q=0;q<k;q++)row[f[q]]=q;
        for(int q=0;q<r;q++)residual[p[q]]=q;
        for(int x:pick.columns){
            int i=row[x];
            if(i<0){
                int j=residual[x];if(j<0)throw logic_error("absent coordinate");
                for(int l:order)if(!chosen[l]&&a[l].at(j)){i=l;break;}
                if(i<0)throw logic_error("dependent locked coordinates");
                row[f[i]]=-1;residual[f[i]]=j;row[x]=i;residual[x]=-1;
                if(r<=512)pivot<8>(i,j);else pivot<16>(i,j);prep++;
            }
            if(chosen[i]||f[i]!=x)throw logic_error("bad locked column");
            chosen[i]=true;
        }
        // In the mobile rows, exactly the closure of the locked columns is zero.
        Bits nonzero;
        for(int i=0;i<k;i++)if(!chosen[i])for(int j=0;j<(r+63)/64;j++)nonzero.w[j]|=a[i].w[j];
        int q=0;for(int j=0;j<r;j++)if(nonzero.at(j)){
            if(q!=j){
                for(int i=0;i<k;i++)if(a[i].at(j)!=a[i].at(q)){a[i].flip(j);a[i].flip(q);}
                swap(p[j],p[q]);
            }
            q++;
        }
        if(q!=live)throw logic_error("closure disagreement");
        // Partial shortening drops a freshly sampled subset of the locked rows.
        int fixed=int(pick.columns.size());
        if(keepfixed<fixed){
            vector<int> pins;for(int i:order)if(chosen[i])pins.push_back(i);
            bool hide[N]{};for(int i=keepfixed;i<fixed;i++)hide[pins[i]]=true;
            int dest=0;
            for(int i=0;i<k;i++)if(!hide[i]){
                if(dest<i){
                    a[dest]=a[i];f[dest]=f[i];chosen[dest]=chosen[i];
                }
                dest++;
            }
            if(dest!=trial_k)throw logic_error("effective dimension");
        }
        k=trial_k;r=trial_r;
        q=0;for(int i=0;i<k;i++)if(!chosen[i])mover[q++]=i;
        if(q!=freecount)throw logic_error("mobile size");
        if(keepfixed){
            // Permute to avoid concentrating all selected locked rows in one list.
            int m[N]{};iota(m,m+k,0);
            for(int j=k-1;j>0;j--){
                int t=setup()%(j+1);swap(m[j],m[t]);swap(f[j],f[t]);swap(a[j],a[t]);
            }
            int inv[N];for(int j=0;j<k;j++)inv[m[j]]=j;
            for(int j=0;j<q;j++)mover[j]=inv[mover[j]];
        }
        iota(sampling,sampling+r,0);
        if(style==2){
            auto noise=setup;
            int perm[N];iota(perm,perm+r,0);
            for(int j=r-1;j>0;j--){
                int t=noise()%(j+1);
                for(int i=0;i<k;i++)if(a[i].at(t)!=a[i].at(j)){a[i].flip(t);a[i].flip(j);}
                swap(p[t],p[j]);swap(perm[t],perm[j]);
            }
            for(int j=0;j<r;j++)sampling[perm[j]]=j;
        }
        if(check){
            validate_basis();
            for(int t=0;t<r;t++){
                bool u=false;for(int i=0;i<freecount;i++)u|=a[mover[i]].at(sampling[t]);
                if(u!=(t<live))throw logic_error("active mask");
            }
        }
        a[k]=Bits{};restarts++;
    }
    template<int D>inline void advance_l(){
        if(!style){advance_b<D>();return;}
        if(bases&&bases%restartEvery==0){
            restart();synchronize();
        }else for(int it=0;it<steps&&live;it++)for(int u=0;u<32;u++){
            int i=mover[moves()%freecount],j=sampling[moves()%live];
            if(!a[i].at(j))continue;
            pivot<D>(i,j);changes++;break;
        }
        ++bases;
    }
    template<int D,int K,int P>void go(){
        const int sr=style==2||live<width+64?r:live;
        if(sr<width+64)throw logic_error("short signature");
        while((elapsed()<end_time||bases<base_goal||quick<fast_goal||checks<full_goal)
               &&bases<budget_bases&&best>1){
            advance_l<D>();
            int off=windows()%(sr-width-63);
            for(int i=0;i<k;i++){index[i]=a[i].slice(off)&mask;sig[i]=a[i].slice(off+width);}
            if(check){
                validate_basis();
                for(int i=0;i<k;i++){
                    hash(path,f[i]);for(int w=0;w<(r+63)/64;w++)hash(path,a[i].w[w]);
                }
                for(int j=0;j<r;j++)hash(path,p[j]);
            }
            if(pad&1)index[L-1]=sig[L-1]=0;
            if(pad&2)index[k-1]=sig[k-1]=0;
            fill_list<K,false,true>();
            if(check)for(int i=0;i<B;i++)valid+=bool(ids[i]);
            stream<D,K,P>();
            inserts+=bin(L);queries+=bin(k-L);quick+=1LL*K*P*bin(k-L);
        }
    }
    template<int D>void dispatch_l(){
        if(way==3&&chunklog==3)go<D,8,1>();
        else if(way==4&&chunklog==4)go<D,16,1>();
        else if(way==5&&chunklog==5)go<D,32,1>();
        else if(way==6&&chunklog==6)go<D,64,1>();
        else if(way==5&&chunklog==3)go<D,8,4>();
        else if(way==6&&chunklog==3)go<D,8,8>();
        else throw logic_error("group size");
    }
    void execute_l(string desc,U seed){
        replace(desc.begin(),desc.end(),'-',' ');
        istringstream opt(desc);string nm;
        opt>>nm>>style>>small>>rounds>>cap>>fraction>>pad>>family>>way>>chunklog>>tau>>fifo>>keep>>ratio>>split>>steps;
        if(!opt||nm!="t"||style<0||style>4||small<0||small>16||rounds<0||rounds>200||
           fraction<0||fraction>100||cap<1||cap>100||pad<0||pad>3||k<12||k>512||r<80||r>1024||
           family<0||family>1||way<3||way>6||chunklog<3||chunklog>way||tau<1||tau>32||
           fifo!=1||(unsigned)keep>1||ratio<10||ratio>800||steps<1||steps>512||split<15||split>85)
            throw logic_error("invalid local settings");
        k0=k;r0=r;
        singles_pairs();
        end_time=limit;
        if(getenv("FLOOR_WORK")&&budget_bases==numeric_limits<long long>::max()){
            const long long chunk=64LL*bin(k0-k0/2);
            fast_goal=100000000;base_goal=4*((fast_goal+chunk-1)/chunk);
            full_goal=checks+25000;limit+=120.;
        }
        if(style){
            rel.discover(h,n,r,small,rounds,seed^518218761ULL);
            pick.choose(*this,rel,(cap*k+50)/100,style,seed^89491221ULL,check);
            if(!pick.closure)style=0;
        }
        freecount=k-int(pick.columns.size());
        keepfixed=(fraction*int(pick.columns.size())+50)/100;
        live=n-pick.closure-freecount;
        if(live<0||freecount<12)throw logic_error("local rank");
        trial_k=freecount+keepfixed;trial_r=(!keepfixed&&live>=80)?live:r;
        setup.seed(seed^618791248384ULL);synchronize();
        sample=1;softbits=actual=64;
        width=clamp(int(round(log2(max(1,bin(min(256,k*split/100)))*ratio/100.))),6,16);
        choose(way);scans=1<<(way-chunklog);
        if(L<2||k-L<2)throw runtime_error("halves too small");
        a[k]=Bits{};
        if(pad&1)rowid[L-1]=k;
        if(pad&2)rowid[k-1]=k;
        patterns();restartEvery=2048;
        memset(table,0,sizeof(table));memset(ids,0,sizeof(ids));buildtime=elapsed();
        if(r<=128)dispatch_l<2>();else if(r<=256)dispatch_l<4>();else if(r<=512)dispatch_l<8>();else dispatch_l<16>();
        if((bases<base_goal||quick<fast_goal||checks<full_goal)&&best>1)
            throw logic_error("work incomplete");
        if(checks!=1LL*k0*(k0+1)/2+grades[2]+grades[3]+grades[4])throw logic_error("support counts");
        if(style&&changes+prep!=swaps)throw logic_error("move counts");
        stats();
        cout<<"F local "<<style<<" "<<small<<" "<<rounds<<" "<<cap<<" "<<fraction<<" "<<rel.passes
            <<" "<<rel.seen<<" "<<rel.row.size()<<" "<<pick.local<<" "<<pick.rank<<" "<<pick.closure<<" "<<pick.columns.size()
            <<" "<<freecount<<" "<<keepfixed<<" "<<live<<" "<<k<<" "<<r<<" "<<restarts<<" "<<prep<<" "<<changes<<" "<<buildtime<<char(10);
        cout<<"F grade "<<pad<<" "<<grades[2]<<" "<<grades[3]<<" "<<grades[4]<<char(10);
        cout<<"F goals "<<base_goal<<" "<<fast_goal<<" "<<full_goal<<" "<<end_time<<char(10);
        cout<<"F m "<<path<<" "<<trace<<" "<<valid<<" "<<tau<<" "<<B<<" "<<L<<" "<<actual<<char(10);
        cout<<"F addr "<<width-chunklog<<" "<<scans;
        for(int j=0;j<scans;j++)cout<<" "<<(offsets[j]>>chunklog);
        cout<<char(10);
    }
};
#ifndef LOCKS_LIBRARY
int main(int argc,char**argv){
    try{
        if(argc<5)throw runtime_error("locks H method seed seconds [origin] [rounds]");
        double t=argc>=6&&stod(argv[5])!=0?stod(argv[5]):now();cout<<setprecision(12);
        U seed=stoull(argv[3]);
        auto s=make_unique<Locks>(argv[1],seed,t,stod(argv[4]));
        if(argc>=7&&stoll(argv[6]))s->budget_bases=stoll(argv[6]);
        s->execute_l(argv[2],seed);
    }catch(const exception&e){cerr<<e.what()<<endl;return 2;}return 0;
}
#endif

struct Catalog: Locks{
    using Locks::Locks;
    struct Record{uint16_t i,j;};
    struct Spec{Record rec;int cost;};
    struct List{
        vector<Record> a;
        vector<int> price;
        int nfree=0,nfixed=0,target=0;
        long long low=0,sum=0,total=0;
    } left,right;
    mt19937_64 planrng;
    int group=0,rule=0,ration=0,front=0;
    long long joined_pairs=0,intersections=0;
    U pattern=52739561;
    Bits local_tail[N+1];
    inline int price(int i,int j)const{
        int d=1+(j!=k);
        for(int b=live>>6;b<(r+63)/64;b++)
            d+=pop(local_tail[i].w[b]^local_tail[j].w[b]);
        return d;
    }
    void assign(vector<int>&a0,vector<int>&b0,vector<int> current){
        if(!group){
            int d=(int(current.size())*split+50)/100;
            a0.assign(current.begin(),current.begin()+d);b0.assign(current.begin()+d,current.end());
            return;
        }
        // Rows with overlapping tails must stay on the same side to get
        // exact additive costs. The component sizes survive mobile pivots.
        int parent[N],owner[N];
        iota(parent,parent+k,0);fill(owner,owner+r,-1);
        auto root=[&](int i){while(i!=parent[i]){parent[i]=parent[parent[i]];i=parent[i];}return i;};
        for(int i:current){
            for(int j=live;j<r;j++)if(a[i].at(j)){
                if(owner[j]<0)owner[j]=i;
                else parent[root(i)]=root(owner[j]);
            }
        }
        vector<vector<int>> comps;
        fill(owner,owner+k,-1);
        for(int i:current){
            int&d=owner[root(i)];
            if(d<0){d=comps.size();comps.emplace_back();}
            comps[d].push_back(i);
        }
        stable_sort(comps.begin(),comps.end(),[](auto&x,auto&y){return x.size()>y.size();});
        for(auto&v:comps){
            int skew=(int(a0.size())+int(b0.size())+int(v.size()))*split;
            int extra=int(a0.size())*100-skew;
            bool go=abs(extra+100*int(v.size()))<=abs(extra);
            auto &dst=go?a0:b0;dst.insert(dst.end(),v.begin(),v.end());
        }
        if(check){
            for(int i:a0)for(int j:b0)
                for(int b=live>>6;b<(r+63)/64;b++)
                    if(local_tail[i].w[b]&local_tail[j].w[b])throw logic_error("interacting parts");
        }
    }
    void select(List&dst,vector<int> mobile,vector<int> pins,bool first){
        const int M=mobile.size(),J=pins.size();
        const int kept=(J*ration+50)/100;
        const int target=bin(M+kept+1);
        if(first&&target>=65536)throw logic_error("list too long");
        if(dst.target&&dst.target!=target)throw logic_error("unstable capacity");
        dst.nfree=M;dst.nfixed=J;dst.target=target;
        if(rule==4)stable_sort(pins.begin(),pins.end(),[&](int i,int j){return price(i,k)<price(j,k);});
        if(rule==0||rule==4)pins.resize(kept);
        mobile.insert(mobile.end(),pins.begin(),pins.end());
        const int len=mobile.size();
        vector<Spec> rows;rows.reserve(bin(len+1));
        for(int t=0;t<len;t++){
            int i=mobile[t];
            rows.push_back({{uint16_t(i),uint16_t(k)},price(i,k)});
            for(int l=0;l<t;l++){
                int j=mobile[l];
                rows.push_back({{uint16_t(i),uint16_t(j)},price(i,j)});
            }
        }
        shuffle(rows.begin(),rows.end(),planrng);
        if(rule==2)rows.resize(target);
        // Use bucket counts for stable ties. A random initial order rotates
        // equally costly records, independently of the exchange RNG.
        int index[N+2]{};
        if(rule!=3){
            for(auto&x:rows)index[x.cost+1]++;
            for(int i=1;i<=n+1;i++)index[i]+=index[i-1];
            vector<Spec> sorted(rows.size());
            for(auto&x:rows)sorted[index[x.cost]++]=x;
            rows.swap(sorted);
            if(rule==5)reverse(rows.begin(),rows.end());
        }
        if(int(rows.size())<target)throw logic_error("record count");
        rows.resize(target);
        dst.a.resize(target);dst.price.resize(target);
        for(int j=0;j<target;j++){
            auto &v=rows[j];int t=front&&first?target-1-j:j;
            dst.a[t]=v.rec;dst.price[t]=v.cost;
            dst.total++;dst.sum+=v.cost;dst.low+=v.cost<=2;
        }
    }
    void schedule(){
        vector<int> mobile,pins,x,y;
        bool freebit[N]{};
        for(int i=0;i<freecount;i++)freebit[mover[i]]=true;
        for(int i=0;i<k;i++){
            (freebit[i]?mobile:pins).push_back(i);
            local_tail[i]=a[i];
            for(int q=0;q<live/64;q++)local_tail[i].w[q]=0;
            if(live&63)local_tail[i].w[live/64]&=~U(0)<<(live&63);
            if(check&&freebit[i]&&local_tail[i].wt())throw logic_error("nonzero mobile tail");
        }
        shuffle(mobile.begin(),mobile.end(),planrng);
        shuffle(pins.begin(),pins.end(),planrng);
        assign(x,y,pins);
        int h=clamp(int(mobile.size())*split/100,2,int(mobile.size())-2);
        // Keep the RNG sequence identical irrespective of which records are retained.
        U saved=planrng();auto outside=planrng;
        planrng.seed(saved^49273011ULL);
        select(left,vector<int>(mobile.begin(),mobile.begin()+h),x,true);
        planrng.seed(saved^826227015ULL);
        select(right,vector<int>(mobile.begin()+h,mobile.end()),y,false);
        planrng=outside;
        memset(ids,0,sizeof(ids));
        if(check){
            int side[N+1]{};
            for(auto*l:{&left,&right}){
                int s=l==&left?1:2;
                for(int i=0;i<l->target;i++){
                    auto a=l->a[i];if(l->price[i]!=price(a.i,a.j))throw logic_error("price");
                    for(int j:{int(a.i),int(a.j)})if(j!=k){
                        if(side[j]&&side[j]!=s)throw logic_error("label reused");
                        side[j]=s;
                    }
                }
            }
        }
    }
    template<int D>inline void combine(int slot,int y){
        int id=ids[slot];if(!id)return;
        auto u=left.a[id-1],v=right.a[y];
        const int d=2+int(u.j!=k)+int(v.j!=k);
        int w=d;
        for(int b=0;b<D;b++)w+=pop(a[u.i].w[b]^a[u.j].w[b]^a[v.i].w[b]^a[v.j].w[b]);
        checks++;grades[d]++;
        if(check){
            int known=d;
            for(int b=live>>6;b<(r+63)/64;b++)
                known+=pop(local_tail[u.i].w[b]^local_tail[u.j].w[b]^local_tail[v.i].w[b]^local_tail[v.j].w[b]);
            if(known>w||known>left.price[id-1]+right.price[y])throw logic_error("cost triangle");
            if(known!=left.price[id-1]+right.price[y])intersections++;
            if(group&&known!=left.price[id-1]+right.price[y])throw logic_error("known cost");
            hash(trace,((U(y)<<16)|U(id))^U(bases));joined_pairs++;
        }
        if(w<best||w<=tie_limit){
            int selected[4],m=0;
            for(int q:{int(u.i),int(u.j),int(v.i),int(v.j)})if(q!=k)selected[m++]=q;
            Bits z=a[u.i];z.add(a[u.j]);z.add(a[v.i]);z.add(a[v.j]);
            if(m!=d)throw logic_error("information order");
            output(z,d,selected,w);
            cout<<"F nav "<<bases<<" "<<checks<<" "<<y<<" "<<id<<" "<<((queries+y+1)<<way)
                <<" "<<left.price[id-1]<<" "<<right.price[y]<<char(10);
        }
    }

    template<int D,int K,int P>void scan(){
        int sr=live<width+64?r:live;
        if(sr<width+64)throw logic_error("not enough bits");
        while((elapsed()<end_time||bases<base_goal||quick<fast_goal||checks<full_goal)
                 &&bases<budget_bases&&best>1){
            auto old=restarts;
            advance_l<D>();if(restarts!=old)schedule();
            int off=windows()%(sr-width-63);
            for(int i=0;i<k;i++){index[i]=a[i].slice(off)&mask;sig[i]=a[i].slice(off+width);}
            sig[k]=index[k]=0;
            if(check){
                validate_basis();
                for(int i=0;i<k;i++){
                    hash(path,f[i]);for(int w=0;w<(r+63)/64;w++)hash(path,a[i].w[w]);
                    for(int t=live;t<r;t++)if(a[i].at(t)!=local_tail[i].at(t))throw logic_error("tail changed");
                }
                for(int j=0;j<r;j++)hash(path,p[j]);
            }
            if(!keep)memset(ids,0,B*sizeof(uint16_t));
            memset(curs,0,(B/K)*sizeof(uint16_t));
            for(int t=0;t<left.target;t++){
                auto u=left.a[t];
                int x=(index[u.i]^index[u.j])/K;
                unsigned slot=x*K+(curs[x]++&(K-1));
                ids[slot]=t+1;
                table[slot]=sig[u.i]^sig[u.j];
            }
            if(check)for(int j=0;j<B;j++)valid+=bool(ids[j]);
#if defined(__AVX512VPOPCNTDQ__) && !defined(SCALAR)
            const __m512i limit64=_mm512_set1_epi64(tau);
#endif
            const unsigned center=~unsigned(K-1);
            for(int y=0;y<right.target;y++){
                const auto u=right.a[y];
                const unsigned base=(index[u.i]^index[u.j])&center;
                const U value=sig[u.i]^sig[u.j];
#if defined(__AVX512VPOPCNTDQ__) && !defined(SCALAR)
                __m512i rhs=_mm512_set1_epi64(value);
                U hits=0;
#pragma GCC unroll 16
                for(int b=0;b<K*P;b+=8){
                    unsigned start=base^offsets[b/K];
                    __m512i word=_mm512_load_si512(table+start+(b%K));
                    __m512i pc=_mm512_popcnt_epi64(_mm512_xor_si512(rhs,word));
                    hits|=U(_mm512_cmp_epu64_mask(pc,limit64,_MM_CMPINT_LE))<<b;
                }
                while(hits){
                    int t=__builtin_ctzll(hits);hits&=hits-1;
                    combine<D>((base^offsets[t/K])+(t%K),y);
                }
#else
                for(int b=0;b<P;b++){
                    unsigned start=base^offsets[b];
                    for(int t=0;t<K;t++)if(__builtin_expect(pop(value^table[start+t])<=tau,0))
                        combine<D>(start+t,y);
                }
#endif
            }
            inserts+=left.target;queries+=right.target;quick+=1LL*K*P*right.target;
        }
    }
    template<int D>void dispatch_c(){
        if(way==3&&chunklog==3)scan<D,8,1>();
        else if(way==4&&chunklog==4)scan<D,16,1>();
        else if(way==5&&chunklog==5)scan<D,32,1>();
        else if(way==6&&chunklog==6)scan<D,64,1>();
        else if(way==5&&chunklog==3)scan<D,8,4>();
        else if(way==6&&chunklog==3)scan<D,8,8>();
        else throw logic_error("group size");
    }
    void run_c(string desc,U seed){
        replace(desc.begin(),desc.end(),'-',' ');
        istringstream opt(desc);string nm;
        opt>>nm>>group>>rule>>ration>>front>>pad>>family>>way>>chunklog>>tau>>fifo>>keep>>ratio>>split>>steps;
        if(!opt||nm!="c"||group<0||group>1||rule<0||rule>5||ration<0||ration>100||front<0||front>1||
                pad!=3||k<12||k>350||r<80||r>1024||family<0||family>1||way<3||way>6||
                tau<1||tau>32||fifo!=1||(unsigned)keep>1||ratio<10||ratio>800||
                steps<1||steps>512||split<15||split>85||chunklog<3||chunklog>way)
            throw logic_error("invalid weighted record settings");
        k0=k;r0=r;
        singles_pairs();
        end_time=limit;
        if(getenv("FLOOR_WORK")&&budget_bases==numeric_limits<long long>::max()){
            const long long chunk=64LL*bin(k0-k0/2);
            fast_goal=100000000;base_goal=4*((fast_goal+chunk-1)/chunk);
            full_goal=checks+25000;limit+=120.;
        }
        style=1;small=10;rounds=20;
        rel.discover(h,n,r,small,rounds,seed^518218761ULL);
        pick.choose(*this,rel,k,style,seed^89491221ULL,check);
        freecount=k-int(pick.columns.size());keepfixed=k-freecount;live=n-pick.closure-freecount;
        if(live<0||freecount<12)throw logic_error("local rank");
        trial_k=k;trial_r=r;
        setup.seed(seed^618791248384ULL);planrng.seed(seed^52715494ULL);
        synchronize();schedule();
        sample=1;softbits=actual=64;
        width=clamp(int(round(log2(max(1,left.target)*ratio/100.))),6,16);
        choose(way);scans=1<<(way-chunklog);
        patterns();restartEvery=2048;
        memset(table,0,sizeof(table));memset(ids,0,sizeof(ids));buildtime=elapsed();
        if(r<=128)dispatch_c<2>();else if(r<=256)dispatch_c<4>();else if(r<=512)dispatch_c<8>();else dispatch_c<16>();
        if((bases<base_goal||quick<fast_goal||checks<full_goal)&&best>1)throw logic_error("work incomplete");
        if(checks!=1LL*k0*(k0+1)/2+grades[2]+grades[3]+grades[4])throw logic_error("support counts");
        if(changes+prep!=swaps)throw logic_error("move counts");
        stats();
        cout<<"F plan "<<group<<" "<<rule<<" "<<ration<<" "<<front<<" "<<rel.passes<<" "<<rel.seen<<" "<<rel.row.size()
            <<" "<<pick.local<<" "<<pick.rank<<" "<<pick.closure<<" "<<keepfixed<<" "<<freecount<<" "<<live
            <<" "<<restarts<<" "<<prep<<" "<<changes<<" "<<buildtime<<char(10);
        for(List*q:{&left,&right})cout<<"F "<<(q==&left?"left":"right")<<" "<<q->nfree<<" "<<q->nfixed<<" "<<q->target
            <<" "<<q->low<<" "<<q->total<<" "<<q->sum<<char(10);
        cout<<"F grade "<<pad<<" "<<grades[2]<<" "<<grades[3]<<" "<<grades[4]<<char(10);
        cout<<"F goals "<<base_goal<<" "<<fast_goal<<" "<<full_goal<<" "<<end_time<<char(10);
        cout<<"F m "<<path<<" "<<trace<<" "<<valid<<" "<<tau<<" "<<B<<" "<<left.target<<" "<<actual<<char(10);
        cout<<"F addr "<<width-chunklog<<" "<<scans;
        for(int j=0;j<scans;j++)cout<<" "<<(offsets[j]>>chunklog);
        cout<<char(10);
    }
};
#ifndef COSTRECORDS_LIBRARY
int main(int argc,char**argv){
    try{
        if(argc<5)throw runtime_error("costrecords H method seed seconds [origin] [rounds]");
        double t=argc>=6&&stod(argv[5])!=0?stod(argv[5]):now();cout<<setprecision(12);
        U seed=stoull(argv[3]);
        auto s=make_unique<Catalog>(argv[1],seed,t,stod(argv[4]));
        if(argc>=7&&stoll(argv[6]))s->budget_bases=stoll(argv[6]);
        s->run_c(argv[2],seed);
    }catch(const exception&e){cerr<<e.what()<<endl;return 2;}return 0;
}
#endif
