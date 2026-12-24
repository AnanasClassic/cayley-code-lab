// Build from the same basis engine, candidate menu, filters and calibration as model.
#include "model_core.hpp"
#include "area.hpp"
struct AreaSearch:Search{
    using Search::Search;
    logarea::Plan plan;
    struct Rule{Param par;int tau;double cost;};
    vector<Rule> rules;
    // Ignore only thresholds whose unfiltered expected count is below 1e-14
    // over the entire horizon for every action. Preserve one live threshold.
    void make_plan(){
        plan.upper=best;
        plan.lower=best-1;
        for(const auto& v:menu){
            auto& tail=tails.at(v.b);
            // Ignoring the signature bits gives a conservative upper bound.
            double bound=log(1e-14)-log(limit*v.m/v.cost);
            int i=int(lower_bound(tail.begin(),tail.end(),bound)-tail.begin());
            plan.lower=min(plan.lower,i+2*v.p);
        }
        plan.lower=max(1,plan.lower);
        int width=plan.upper-plan.lower;
        for(const auto& v:menu){
            const auto& cdf=tails.at(v.b);
            vector<double> q(width);
            for(int tau=0;tau<=L;tau++){
                double mass=exp(lp[tau]);
                double cost=max(1e-10,v.cost+v.m*exp(lc[tau])*per[v.p]);
                logarea::Offer a{int(rules.size()),vector<double>(width)};
                for(int j=0;j<width;j++){
                    int u=j+plan.lower-2*v.p-tau;
                    if(u>=0)q[j]+=mass*(u>=int(cdf.size())?1.:exp(cdf[u]));
                    a.rate[j]=v.m*q[j]/cost;
                }
                rules.push_back({v,tau,cost});
                logarea::insert(plan.pool,std::move(a));
            }
        }
        plan.build(limit);
    }
    void run_area(long long rounds){
        if(k<8 || r<68 || !(limit>1 && limit<=1000))throw runtime_error("invalid domain");
        phase="init";singles_pairs();prepare();
        if(best<=1 || !calibrate()){cout<<"P "<<elapsed()<<" "<<bases<<" 0 0 0\n";stats();return;}
        cout<<"P "<<elapsed()<<" "<<bases<<" "<<menu.size()<<" "<<per[1]<<" "<<per[2]<<"\n";
        if(best==1 || timeup()){stats();return;}
        const double t=elapsed();
        make_plan();
        const double built=elapsed();
        cout<<"B "<<t<<" "<<built<<" "<<plan.lower<<" "<<plan.upper<<" "<<rules.size()<<" "<<plan.pool.size()<<" "<<logarea::K<<"\n";
        for(auto& par:menu)cout<<"C "<<par.p<<" "<<par.g<<" "<<par.b<<" "<<par.m<<" "<<par.cost<<"\n";
        phase="area";
        while(best>1 && bases<rounds){
            double at=elapsed();
            if(at>=limit)break;
            int w=best;double end=limit;
            Rule rule{};
            int action=-1;
            if(w>plan.lower){
                action=plan.pick(w,at,end);
                rule=rules[action];
            }else{
                // Outside the numerically resolvable tail use the baseline log score.
                auto fallback=choose(w-1,false);
                rule={fallback.a,fallback.tau,fallback.secs};
            }
            double ready=elapsed();
            long long b0=bases;
            while(bases<rounds && best==w && elapsed()<end)step(rule.par,rule.tau);
            cout<<"A "<<at<<" "<<end<<" "<<w<<" "<<action<<" "<<rule.par.p<<" "<<rule.par.g<<" "<<rule.par.b<<" "
                <<rule.tau<<" "<<rule.cost<<" "<<ready-at<<" "<<bases-b0<<" "<<elapsed()<<"\n";
        }
        stats();
    }
};
int main(int argc,char** argv){
    try{
        if(argc<5||argc>7||string(argv[2])!="area")throw runtime_error("area H area seed seconds [origin] [passes]");
        double origin=argc>=6 && stod(argv[5])!=0?stod(argv[5]):now();
        auto x=make_unique<AreaSearch>(argv[1],stoull(argv[3]),origin,stod(argv[4]));
        cout<<setprecision(15);
        x->run_area(argc==7?stoll(argv[6]):(1LL<<61));
    }catch(const exception& e){cerr<<e.what()<<"\n";return 2;}
}
