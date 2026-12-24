#include <numeric>
#if defined(__BMI2__)
#include <immintrin.h>
#endif
// Move-by-move controls. All potential values are precomputed in tables.
// The same machine code performs proposals, acceptance, and candidate tests.
#define TEMPER_LIBRARY
#include "temper.cpp"
struct EqualWalk:Temper{
    using Temper::Temper;
    // Expected sign of the intersection of a fixed u-subset and a random w-subset.
    static double character(int n,int w,int u){
        if(u==0)return 1;
        if(n<1||u>n||w<0||w>n)throw logic_error("character parameters");
        double a=1.,b=1.-2.*w/n;
        for(int j=1;j<u;j++){
            double v=((n-2.*w)*b-j*a)/(n-j);a=b;b=v;
        }
        return b;
    }
    static double divergence(double u,double p){
        return u*log(u/p)+(1.-u)*log((1.-u)/(1.-p));
    }
    int kind=0;
    long long ordinary=0,missing=0;
    mt19937_64 extra;
    uint16_t pairs[32768]{};
    U challenge=70253851;
    inline void hash(U x){challenge=(challenge^x)*0x100000001b3ULL;}
    template<bool common>inline void full(){
        int start=windows()%k;
        for(int j=0;j<k;j++){rowid[j]=start;if(++start==k)start=0;}
        int off=offset();
        for(int j=0;j<k;j++){
            U x=a[rowid[j]].slice(off);
            sig[j]=x&mask;
        }
        memset(table,0,B*sizeof(U));
        for(int i=1;i<L;i++)for(int j=0;j<i;j++)
            table[sig[i]^sig[j]]=U((i<<8)|j);
        int M=bin(L),id=extra()%M,delta;
        do{delta=1+int(extra()%(M-1));}while(gcd(delta,M)!=1);
        hash(id);hash(delta);hash(rowid[0]);hash(off);
        for(int j=L+1;j<k;j++){
            U x=sig[j];
            for(int i=L;i<j;i++){
                U entry=table[x^sig[i]];
                const U uniform_pair=pairs[id];
                id+=delta;if(id>=M)id-=M;
                ordinary+=bool(entry);
                missing+=!entry;
                U left=common||!entry?uniform_pair:entry;
                if(check){
                    if(!(0<(left>>8)&&(left>>8)<U(L)&&(left&255)<(left>>8)))throw logic_error("bad pair");
                    if constexpr(common)hash((left<<32)|(U(j)<<16)|i);
                }
                check4(left,j,i);
            }
        }
        inserts+=M;queries+=bin(k-L);quick+=bin(k-L);
    }
#include "tangent.inc"
#include "family.inc"
#include "foldtest.inc"
    void runenergy(string method,U seed){
        if(method.rfind("top-",0)==0){toprule=true;method.replace(0,3,"hit");}
        size_t pos=method.find('-');
        string ctl=method.substr(0,pos);
        kind=ctl=="hit"?0:ctl=="all"?1:ctl=="common"?2:-1;
        if(kind<0||pos==string::npos)throw logic_error("mode");
        method="e-"+method.substr(pos+1);
        extra.seed(seed^0xeaa63d2c07bb0939ULL);
        steps=128;focus=1;tau=12;restartEvery=2048;board=0;
        beta=50;center=45;tilt=0;potential=0;
        graph(seed);
        config(method,seed);
        double base=(1-exp(-.45))/2,fixed=4./k;
        double z=0.;int w=0;
        while(w<n/2&&z<r*log(2.)){
            ++w;z+=log((n-w+1.)/w);
        }
        double degree=double(accumulate(d,d+n,0))/n;
        double rho=clamp((w*clamp((degree-2.)/3.,.3,1.)-4.)/r,.075,.32);
        double x=rho,y=fixed;
        if(method=="e-corr"){
            // A fixed pair of saddle parameters for the initial observed slot counts.
            // The active walk still only uses an integer increment lookup.
            int bins[Dmax+1][Dmax+1]{};
            for(int j=0;j<m;j++)bins[cnt[j]][len[j]-cnt[j]]++;
            auto calibrate=[&](bool e){
                double l=.000001,h=.49999;
                for(int k1=0;k1<28;k1++){
                    double a=(l+h)*.5,b=e?y:x,impact=0.;
                    for(int i=1;i<=Dmax;i++)for(int j=0;j<=Dmax-i;j++){
                        int number=e?bins[i][j]:bins[j][i];if(!number)continue;
                        double c=pow(1.-2.*a,i-1)*pow(1.-2.*b,j);
                        impact+=i*number*(a*(1.-c)/(1.+(1.-2.*a)*c)-(e?rho:fixed));
                    }
                    if(impact<0)l=a;else h=a;
                }
                return (l+h)*.5;
            };
            for(int j=0;j<6;j++){x=calibrate(true);y=calibrate(false);}
        }
        if(method.rfind("e-h",0)==0)star_config(method);
        else if(method=="e-policy")fit_parameters();
        else if(method=="e-pair"||method=="e-rich"||method=="e-center"||method=="e-zero"){
            const int U0=method=="e-pair"||method=="e-zero"?0:100;
            const int A=method=="e-rich"?150:0;
            beta=method=="e-zero"?0:75;
            for(int j=0;j<m;j++){
                auto g=[&](int t){
                    double mu=double(r-1)/(n-2)*(len[j]-1)*U0/100.;
                    double value=.5*t*(t-1)-t*mu;
                    if(method=="e-rich")value+=t==1?1.5:0.;
                    return int(lround(S*value));
                };
                for(int t=1;t<=len[j];t++)inc[j][t]=g(t)-g(t-1);
            }
            for(int i=0;i<n;i++)field[i]=-int(lround(S*(A/100.)*d[i]));
            for(int i=0;i<=SZ;i++)probs[i]=exp(-beta*i/(100.*S));
        }else if(method=="e-fixed"||method=="e-rate"||method=="e-corr"){
            int target=clamp(int(lround(r*(method=="e-fixed"?base:rho))),1,r-1);
            for(int j=0;j<m;j++){
                auto g=[&](int t){
                    int h=len[j]-t;
                    double val;
                    if(method=="e-corr"){
                        val=log1p(pow(1-2*x,t)*pow(1-2*y,h))+t*divergence(rho,x)+h*divergence(fixed,y);
                    }else{
                        double u=character(r,target,t)*character(k,4,h);
                        val=log1p(clamp(u,-.99999999,1.));
                    }
                    return int(lround(S*50.*val));
                };
                for(int t=1;t<=len[j];t++)inc[j][t]=g(t)-g(t-1);
            }
        }else if(method=="e-anti"){
            for(int j=0;j<m;j++)for(int t=1;t<=len[j];t++)inc[j][t]=-inc[j][t];
        }else if(method!="e-log")throw runtime_error("unknown energy");
        rescale();
        int attempts=steps;steps=0;choose(0);steps=attempts;
        if(slots)fill(table,table+B,U(0));
        singles_pairs();
        if(L<4||L>256)throw logic_error("left size");
        if(toprule&&slots!=8)throw logic_error("only K8 top");
        if(getenv("QUOTA_FULL")&&budget_bases>0&&slots==8&&tau==18&&!toprule)floor_checks=checks+1000000;
        int s=0;for(int i=1;i<L;i++)for(int j=0;j<i;j++)pairs[s++]=(i<<8)|j;
        if(s!=bin(L))throw logic_error("pair count");
        if(getenv("QUOTA_WALL")&&budget_bases==0)limit=wall_target;
        while((elapsed()<wall_target||bases<budget_bases||checks<floor_checks)&&!timeup()&&best>1){
            if(r<=128)walk<2>();else if(r<=256)walk<4>();else if(r<=512)walk<8>();else walk<16>();
            if(r<=128)batch<2>();else if(r<=256)batch<4>();else if(r<=512)batch<8>();else batch<16>();
            if(check){
                validate_basis();audit_star();
                int save[M];copy(cnt,cnt+m,save);update_counts();
                if(!equal(cnt,cnt+m,save))throw logic_error("pivot count");
            }
            if((bases&31)==1)stratify();
            if(bases==budget_bases){
                cout<<"F fallback "<<fallback<<" "<<ranktrace<<char(10);
                if(kind&&(ordinary+missing!=queries||queries+1LL*k*(k+1)/2!=checks))throw logic_error("fixed checks");
                cout<<"F same "<<kind<<" "<<ordinary<<" "<<missing<<" "<<challenge<<"\n";
                cout<<"F fixed "<<bases<<" "<<proposed<<" "<<legal<<" "<<passed<<" "<<inserts<<" "<<queries
                    <<" "<<quick<<" "<<checks<<" "<<best<<" "<<elapsed()<<"\n";
            }
        }
        if(bases<budget_bases||checks<floor_checks)throw logic_error("fixed budget incomplete");
        cout<<"F top "<<toprule<<" "<<fallback<<" "<<floor_checks<<" "<<ranktrace<<char(10);
        if(toprule&&checks!=1LL*k*(k+1)/2+queries)throw logic_error("top checks");
        cout<<"F star "<<stars<<" "<<n1sum<<" "<<n2sum<<" "<<n3sum<<" "<<truthSum<<char(10);
        finish();stats();cout<<"B "<<proposed<<" "<<legal<<" "<<passed<<"\n";
        cout<<"F end "<<rho<<" "<<fixed<<" "<<x<<" "<<y<<"\n";
    }
    template<int W> inline void walk(){
        if(bases && bases%restartEvery==0){
            restart();update_counts();if(onStar)reset_star();
        }else for(int c=0;c<steps;c++){
            const int i=draw(k),j=draw(r);
            proposed++;
            if(!a[i].at(j))continue;
            legal++;
            int q;
            if(onStar)q=swap_star(p[j],f[i]);
            else {q=decrease(p[j]);q+=increase(f[i]);}
            if(q<0 && unit()>=(-q<=SZ?probs[-q]:exp(double(beta)*tune*q/(10000.*S)))){
                if(onStar){
                    int reverse_delta=swap_star(f[i],p[j]);if(check&&reverse_delta!=-q)throw logic_error("inconsistent reversal");
                }else{decrease(f[i]);increase(p[j]);}continue;
            }
            exchange<W>(i,j);
        }
        bases++;
    }
    double wall_target=0.;
};
#ifndef FOLD_LIBRARY
int main(int argc,char**argv){
    try{
        if(argc<6)throw runtime_error("energetic H method seed seconds origin [rounds]");
        const U seed=stoull(argv[3]);const double wall=stod(argv[4]);
        auto v=make_unique<EqualWalk>(argv[1],seed,stod(argv[5])!=0?stod(argv[5]):now(),wall+90);
        cout<<setprecision(12);
        v->budget_bases=argc>6?stoll(argv[6]):4096;
        v->wall_target=wall;
        v->runenergy(argv[2],seed);
    }catch(const exception&e){cerr<<e.what()<<endl;return 2;}
}
#endif
