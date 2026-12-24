// C++17. Certified threshold enumeration for binary linear codes from a parity check matrix.
// Four fixed-cover baselines and joint allocation share one systematic enumeration kernel.
#include "wide.hpp"
#include "dual.hpp"
#include <memory>
#include <sstream>
#include <set>
using namespace ac;
struct Timeout{};
struct Cover:Code{
    using Code::Code;
    vector<Vec> generator(){
        if(n>256||k>128)throw runtime_error("coverdense needs n <= 256, k <= 128");
        vector<Vec> cols(n);
        for(int i=0;i<k;i++){
            cols[f[i]]=unit(i);
            for(int j=0;j<r;j++)if(a[i].at(j))cols[p[j]]|=unit(i);
        }
        return cols;
    }
    void tick(){if(timeup())throw Timeout{};}
    set<array<U,4>> winners;
    double plan_time=0.,wall_first=0.,wall_best=0.,kernel_time=0.;
    I completed=0,batch=0,total_cost=0;
    int cap=0,calls=0,fails=0,augmentations=0,covered=-1;
    long long visits=0;
    struct System {
        int coord[256]{};
        // Structure-of-arrays form for consecutive tests in the innermost loop.
        alignas(64) U row[4][128]{};
    };
    void prepare(Packing&mat,const vector<int>&T,System &A){
        Basis e;bool have[256]{};
        for(int x:T){
            A.coord[e.rank]=x;have[x]=true;
            if(!e.insert(mat.g[x]))throw logic_error("not independent");
        }
        for(int x=0;x<n && e.rank<k;x++)if(!have[x]&&e.insert(mat.g[x])){
            A.coord[e.rank-1]=x;have[x]=true;
        }
        if(e.rank!=k)throw logic_error("rank");
        int j=0;
        for(int x=0;x<n;x++)if(!have[x]){
            Vec v;
            if(!e.express(mat.g[x],v))throw logic_error("not spanning");
            A.coord[k+j]=x;
            while(v){int a=bitof(v);v&=v-1;A.row[j>>6][a]|=U(1)<<(j&63);}
            j++;
        }
    }
    void hit(const System&A,Vec msg,int wt){
        // Reconstruct via all k positions and the parity columns, verify on original H.
        Bits x;U rest[4]{};
        while(msg){
            int i=bitof(msg);msg&=msg-1;x.flip(A.coord[i]);
            for(int j=0;j<4;j++)rest[j]^=A.row[j][i];
        }
        for(int j=0;j<r;j++)if((rest[j>>6]>>(j&63))&1)x.flip(A.coord[k+j]);
        verify(x,wt);
        double t=elapsed();if(t>=limit)throw Timeout{};
        if(wt<best){
            if(winners.empty())wall_first=t;
            wall_best=t;best=wt;winners.clear();
            cout<<"E "<<t<<" "<<wt;
            for(int i=0;i<n;i++)if(x.at(i))cout<<" "<<i+1;
            cout<<'\n';
        }
        winners.insert({x.w[0],x.w[1],x.w[2],x.w[3]});
    }
    template<int D> struct State{
        U v[D]{};
        inline State add(const System&A,int i)const{
            State s;
            for(int j=0;j<D;j++)s.v[j]=v[j]^A.row[j][i];
            return s;
        }
        inline int weight()const{
            int w=0;for(int j=0;j<D;j++)w+=pop(v[j]);
            return w;
        }
    };
    inline void charge(int n){
        batch+=n;
        if(batch>131071){completed+=batch;batch=0;tick();}
    }
    // Enumerate exactly c more choices among 0,...,m-1. Each terminal vector
    // has systematic weight w, including the fixed outside subset.
    template<int D> void choose(const System&A,int m,int c,int w,Vec msg,State<D>x){
        if(c==1){
            int threshold=min(best,cap)-w;
            charge(m);
            for(int i=0;i<m;i++){
                int wt=x.add(A,i).weight();
                if(__builtin_expect(wt<=threshold,0)){
                    hit(A,msg|unit(i),w+wt);threshold=min(best,cap)-w;
                }
            }
        }else for(int i=c-1;i<m;i++)choose(A,i,c-1,w,msg|unit(i),x.add(A,i));
    }
    template<int D> void enumerate(const System&A,int s,int q){
        State<D>x;
        if(k-s>=63)throw runtime_error("too many cosets");
        int h=0;Vec mask=0;
        for(U j=0;j<(U(1)<<(k-s));j++){
            if(j){
                int i=s+__builtin_ctzll(j);
                x=x.add(A,i);mask^=unit(i);h+=(mask&unit(i))?1:-1;
                int weight=x.weight()+h;
                if(weight<=min(best,cap))hit(A,mask,weight);
                charge(1);
            }
            for(int c=1;c<q;c++)choose(A,s,c,h+c,mask,x);
        }
    }
    void do_cap(Packing&mat,string method,int W,int B,bool plan_only){
        cap=W;
        double st=elapsed();Global d(mat,W,[&]{tick();});
        if(method=="optimal"||method=="dual")d.global(method=="optimal"?0:B);
        else if(method=="hybrid"){d.initial();d.fullsets(false,k);d.global(1);}
        else if(method=="classic"){d.initial();d.fullsets(true,k);d.separate(true);}
        else d.run(method,B);
        auto &plan=d.best;
        total_cost=clamp_cost(Wide(total_cost)+plan.cost);
        visits+=d.visits;
        calls=mat.calls;fails=mat.fail;augmentations=mat.aug;
        cout<<"P "<<W<<" "<<plan.cost<<" "<<plan.show()<<"\n";
        for(auto&v:d.sets){cout<<"T";for(int u:v)cout<<" "<<u+1;cout<<"\n";}
        vector<System>A(d.sets.size());
        for(size_t i=0;i<A.size();i++)prepare(mat,d.sets[i],A[i]);
        plan_time+=elapsed()-st;
        tick();
        if(plan_only)return;
        st=elapsed();
        for(size_t i=0;i<A.size();i++){
            auto u=plan.items[i];int s=u.s,q=u.q;
            if(method=="bz"){q+=k-s;s=k;}
            I start=completed+batch;
            if(r<=64)enumerate<1>(A[i],s,q);
            else if(r<=128)enumerate<2>(A[i],s,q);
            else if(r<=192)enumerate<3>(A[i],s,q);
            else enumerate<4>(A[i],s,q);
            if(completed+batch-start!=u.cost)throw logic_error("list size");
            tick();
        }
        kernel_time+=elapsed()-st;
        covered=W;
    }
    int guess(){
        long double p=ldexp(1.L,-r),z=0;
        for(int w=1;w<=n;w++){
            p*=(n-w+1.L)/w;z+=p;
            if(z>=1)return w;
        }
        return n;
    }
    void run(string method,int W,int B,bool plan_only){
        bool automatic=W<0,timeout=false;int w=automatic?guess():W;
        Packing mat(generator(),k);
        try{
            do {
                do_cap(mat,method,w,B,plan_only);
                if(!automatic||plan_only||!winners.empty()||w==n)break;
                w++;
            }while(true);
        }catch(Timeout&){timeout=true;}
        double duration=elapsed();
        string status=timeout?"timeout":plan_only?"plan":winners.empty()?"lower":"exact";
        cout<<"R "<<status<<" "<<n<<" "<<k<<" "<<covered<<" "<<(winners.empty()?0:best)
           <<" "<<winners.size()<<" "<<completed+batch<<" "<<total_cost<<" "<<plan_time
           <<" "<<kernel_time<<" "<<wall_first<<" "<<wall_best<<" "<<duration<<" "
           <<mat.calls<<" "<<mat.fail<<" "<<mat.aug<<" "<<visits<<"\n";
        for(auto &x:winners){
            cout<<"W";
            for(int i=0;i<n;i++)if((x[i>>6]>>(i&63))&1)cout<<" "<<i+1;
            cout<<"\n";
        }
    }
};
int main(int argc,char**argv){
    try{
        if(argc<6)throw runtime_error("coverdense H method W B seconds [origin] [seed] [plan|run]");
        cout<<setprecision(12);
        double start=argc>6&&stod(argv[6])!=0?stod(argv[6]):now();
        U seed=argc>7?stoull(argv[7]):458669;
        auto solver=make_unique<Cover>(argv[1],seed,start,stod(argv[5]));
        solver->run(argv[2],stoi(argv[3]),stoi(argv[4]),argc>8&&string(argv[8])=="plan");
    }catch(const exception&e){cerr<<e.what()<<endl;return 2;}
}
