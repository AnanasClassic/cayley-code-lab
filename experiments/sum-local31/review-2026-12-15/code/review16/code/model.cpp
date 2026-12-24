// Use the unchanged reference engine for the basis, weight checks, and SUM kernel.
#include "sum_core.hpp"
#include <map>
#include <set>
#include <tuple>
#include <limits>
namespace {
constexpr int L=48, pilot_threshold=12, max_exp=20;
constexpr double neg=-1e100;
inline double addlog(double x,double y){
    if(x<y) swap(x,y);
    return x-y>40?x:x+log1p(exp(y-x));
}
// log P[Binomial(n, 1/2) <= x], with log-point masses when cdf=false.
vector<double> law(int n,bool cdf){
    vector<double> out(n+1); double term=-n*log(2.),a=neg;
    for(int j=0;j<=n;j++){
        a=addlog(a,term);out[j]=cdf?min(0.,a):term;
        if(j<n)term+=log(double(n-j)/(j+1));
    }
    return out;
}
inline double capped(double lambda,int g){
    // E[min(Poisson(lambda), g)].
    double v=g,pr=exp(-lambda);
    for(int j=0;j<g;j++){v-=(g-j)*pr;pr*=lambda/(j+1);}
    return max(0.,min(v,lambda));
}
struct Param{
    int p=2,g=1,b=16;
    double m=0,cost=0;
};
struct Pick{
    Param a;int tau=15;double util=neg,logmu=neg,secs=0;
};
struct Cell{U sig;int id;};
struct Search:Direct{
    using Direct::Direct;
    unique_ptr<Cell[]> tab;
    unique_ptr<int[]> used;
    unsigned keys[N]; U signs[N];
    vector<Param> menu;
    vector<double> lp=law(L,false),lc=law(L,true);
    map<int,vector<double>> tails;
    double per[3]{};
    int legacyWidth()const{return clamp(int(round(log2(max(1,bin(k/2))))),6,16);}
    static int list_count(int size,int p){return p==1?size:bin(size);}
    void addcap(int t,int g,int b){
        for(const auto&v:menu)if(t==v.p&&g==v.g&&b==v.b)return;
        long left=list_count(k/2,t),right=list_count(k-k/2,t);
        double m=right*capped(double(left)/(1<<b),g);
        menu.push_back({t,g,b,m,0});
    }
    void prepare(){
        if(k<8||r<68)throw runtime_error("domain: k>=8 and rank>=68 required");
        tab.reset(new Cell[1<<max_exp]);used.reset(new int[1<<max_exp]);
        addcap(2,1,legacyWidth());
        for(int t:{1,2})for(int g:{1,4,16})for(int delta:{-2,0,2}){
            int lg=__builtin_ctz(unsigned(g));
            int b=clamp(int(round(log2(list_count(k/2,t))))-lg+delta,1,max_exp-lg);
            addcap(t,g,b);
        }
        // Keep probes independent of the two PRNGs of the basis walk.
        mt19937 gen(6841);shuffle(menu.begin(),menu.end(),gen);
    }
    template<int T,int G> void grouped(int b,int tau){
        const int half=k/2,bins=1<<b,mask=bins-1;
        const int gap=max(16,b),offset=windows()%(r-L-gap+1);
        for(int i=0;i<k;i++){
            keys[i]=a[i].slice(offset)&mask;
            signs[i]=a[i].slice(offset+gap)&((U(1)<<L)-1);
        }
        memset(used.get(),0,sizeof(int)*bins);
        auto put=[&](unsigned u,U s,int id){
            int pos=used[u]++&(G-1);
            tab[u*G+pos]=Cell{s,id};
        };
        auto probe=[&](unsigned u,U s,int i,int j){
            int size=min(used[u],G);
            for(int t=0;t<size;t++){
                Cell z=tab[u*G+t];
                if(pop(z.sig^s)>tau)continue;
                if constexpr(T==1){int ix[]={z.id,i};score<2>(ix);}
                else quad(z.id>>13,z.id&8191,i,j);
            }
        };
        if constexpr(T==1){
            for(int i=0;i<half;i++)put(keys[i],signs[i],i);
            for(int i=half;i<k;i++)probe(keys[i],signs[i],i,-1);
        }else{
            for(int i=1;i<half;i++)for(int j=0;j<i;j++)
                put(keys[i]^keys[j],signs[i]^signs[j],(i<<13)|j);
            for(int i=half+1;i<k;i++)for(int j=half;j<i;j++)
                probe(keys[i]^keys[j],signs[i]^signs[j],i,j);
        }
        inserts+=list_count(half,T);queries+=list_count(k-half,T);
    }
    void step(const Param& a,int tau){
        next(4);
        if(a.p==2 && a.g==1 && a.b<=16)sweep<Direct::SIEVE>(a.b,tau,[](U,int){},0);
        else if(a.p==1){
            if(a.g==1)grouped<1,1>(a.b,tau);
            else if(a.g==4)grouped<1,4>(a.b,tau);
            else grouped<1,16>(a.b,tau);
        }else{
            if(a.g==1)grouped<2,1>(a.b,tau);
            else if(a.g==4)grouped<2,4>(a.b,tau);
            else grouped<2,16>(a.b,tau);
        }
        if(getenv_verify)validate_basis();
    }
    template<int T> double onecheck(){
        constexpr int count=4096; int idx[count][4];mt19937 gen(1249);int h=k/2;
        for(auto& v:idx){
            int i=gen()%h,j=gen()%(h-1),l=gen()%(k-h),z=gen()%(k-h-1);
            v[0]=i;v[1]=h+l;v[2]=j+(j>=i);v[3]=h+z+(z>=l);
        }
        double t=now();
        for(auto& v:idx)score<2*T>(v);
        return max(1e-10,(now()-t)/count);
    }
    bool calibrate(){
        phase="pilot";per[1]=onecheck<1>();per[2]=onecheck<2>();
        for(auto& a:menu){
            int reps=clamp(120000/(k*8+a.g*list_count(k-k/2,a.p)),1,4);
            auto count=checks;double t=now();
            for(int j=0;j<reps;j++){
                if(timeup()||best<=1)return false;
                step(a,pilot_threshold);
            }
            double dt=(now()-t)/reps;
            // Measured sweep time including memory traffic, subtract observed full checks.
            a.cost=max(.5*dt,dt-per[a.p]*(checks-count)/reps);
            if(!tails.count(a.b))tails[a.b]=law(r-L-a.b,true);
        }
        return true;
    }
    Pick choose(int target,bool force_sum){
        Pick out;
        for(const auto& a:menu){
            const auto& cdf=tails.at(a.b);
            double good=neg;
            for(int j=0;j<=L;j++){
                int x=target-2*a.p-j;
                if(x>=0)good=addlog(good,lp[j]+(x>=int(cdf.size())?0.:cdf[x]));
                if(force_sum && (a.p!=2||a.b!=legacyWidth()||a.g!=1||j!=15))continue;
                double secs=max(1e-10,a.cost+a.m*exp(lc[j])*per[a.p]);
                double mlog=log(a.m)+good;
                double hit=mlog<-20?mlog:log(-expm1(-exp(mlog)));
                double score=hit-log(secs);
                if(score>out.util||out.secs==0)out={a,j,score,mlog,secs};
            }
        }
        return out;
    }
    void solve(string mode,long long rounds){
        if(k<8||r<68)throw runtime_error("model requires k>=8 and r>=68");
        phase="init";singles_pairs();
        if(mode=="replay"){
            while(bases<rounds&&!timeup()&&best>1)step({2,1,legacyWidth()},15);
            stats();return;
        }
        prepare();
        if(!calibrate()){cout<<"P "<<elapsed()<<" "<<bases<<" 0 0 0\n";stats();return;}
        cout<<"P "<<elapsed()<<" "<<bases<<" "<<menu.size()<<" "<<per[1]<<" "<<per[2]<<"\n";
        phase="main";
        while(!timeup()&&best>1&&bases<rounds){
            int old=best;long long startbase=bases,before=checks;
            double t=now();
            Pick rule=choose(old-1,mode=="pilot");auto a=rule.a;
            double choose_end=now();
            while(!timeup()&&best==old&&bases<rounds)step(a,rule.tau);
            cout<<"D "<<old<<" "<<a.p<<" "<<a.g<<" "<<a.b<<" "<<rule.tau<<" "
                <<a.m<<" "<<rule.logmu<<" "<<rule.secs<<" "<<bases-startbase<<" "<<checks-before<<" "
                <<now()-choose_end<<" "<<choose_end-t<<"\n";
        }
        stats();
    }
};
}
int main(int argc,char** argv){
    try{
        if(argc<5||argc>7)throw runtime_error("model H model|pilot|replay seed seconds [origin] [rounds]");
        string m=argv[2];if(m!="model"&&m!="pilot"&&m!="replay")throw runtime_error("unknown method");
        double t=(argc>=6&&stod(argv[5])!=0)?stod(argv[5]):now();double sec=stod(argv[4]);
        if(!(sec>0&&isfinite(sec)))throw runtime_error("invalid duration");
        auto x=make_unique<Search>(argv[1],stoull(argv[3]),t,sec);
        cout<<setprecision(12);x->solve(m,argc>6?stoll(argv[6]):(1LL<<61));
    }catch(const exception& e){cerr<<e.what()<<"\n";return 2;}
}
