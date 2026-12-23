// Search three nested subcodes obtained by fixing or sampling information
// coordinates determining a set of small local checks in the original code.
#define BLEND_LIBRARY
#include "blendmeter.cpp"
#include "localbasis.hpp"
#include "protect.hpp"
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
                pivot<8>(i,j);prep++;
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
        opposite::Protect hedge;hedge.read(desc);
        replace(desc.begin(),desc.end(),'-',' ');
        istringstream opt(desc);string nm;
        opt>>nm>>style>>small>>rounds>>cap>>fraction>>pad>>family>>way>>chunklog>>tau>>fifo>>keep>>ratio>>split>>steps;
        if(!opt||nm!="t"||style<0||style>4||small<0||small>16||rounds<0||rounds>200||
           fraction<0||fraction>100||cap<1||cap>100||pad<0||pad>3||k<12||k>512||r<80||r>512||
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
            else hedge.before(*this,pick,seed,check,end_time);
        }
        cout<<"F hedge "<<hedge.view<<" "<<hedge.mode<<" "<<hedge.remaining<<" "<<hedge.batches<<" "<<hedge.steps<<" "<<hedge.cut<<" "<<best<<" "<<elapsed()<<char(10);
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
        if(r<=128)dispatch_l<2>();else if(r<=256)dispatch_l<4>();else dispatch_l<8>();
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
