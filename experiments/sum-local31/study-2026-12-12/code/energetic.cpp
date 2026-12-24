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
    void runenergy(string method,U seed){
        steps=128;focus=1;tau=12;restartEvery=2048;board=0;
        beta=50;center=45;tilt=0;potential=0;
        graph(seed);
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
        if(method=="e-pair"||method=="e-rich"||method=="e-center"||method=="e-zero"){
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
        choose(0);singles_pairs();
        while((elapsed()<wall_target||bases<budget_bases)&&!timeup()&&best>1){
            if(r<=128)walk<2>();else if(r<=256)walk<4>();else if(r<=512)walk<8>();else walk<16>();
            projection<0>();
            if(check){
                validate_basis();
                int save[M];copy(cnt,cnt+m,save);update_counts();
                if(!equal(cnt,cnt+m,save))throw logic_error("pivot count");
            }
            if(bases==budget_bases){
                cout<<"F fixed "<<bases<<" "<<proposed<<" "<<legal<<" "<<passed<<" "<<inserts<<" "<<queries
                    <<" "<<quick<<" "<<checks<<" "<<best<<" "<<elapsed()<<"\n";
            }
        }
        if(bases<budget_bases)throw logic_error("fixed budget incomplete");
        stats();cout<<"B "<<proposed<<" "<<legal<<" "<<passed<<"\n";
        cout<<"F end "<<rho<<" "<<fixed<<" "<<x<<" "<<y<<"\n";
    }
    double wall_target=0.;
};
int main(int argc,char**argv){
    try{
        if(argc<6)throw runtime_error("energetic H method seed seconds origin [rounds]");
        const U seed=stoull(argv[3]);const double wall=stod(argv[4]);
        auto v=make_unique<EqualWalk>(argv[1],seed,stod(argv[5]),wall+90);
        cout<<setprecision(12);
        v->budget_bases=argc>6?stoll(argv[6]):4096;
        v->wall_target=wall;
        v->runenergy(argv[2],seed);
    }catch(const exception&e){cerr<<e.what()<<endl;return 2;}
}
