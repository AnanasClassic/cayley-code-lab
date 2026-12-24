// Joint depth and window allocation for exact minimum distance. C++17.
// Only a completed layer can raise the lower bound. Partial searches
// retain both the best independently checked word and the previous certificate.
#define DIRECT_LIBRARY
#include "direct.cpp"
#include "edgeframe.hpp"
#include "edgeplan.hpp"
struct Extended:Direct{
    using Direct::Direct;
    proj::Work usage;
    int projected=0;
    void sample_budget(int rule){
        if(!rule||!precision){upper_probe();return;}
        even=true;
        for(int i=0;i<k;i++)if(!(a[i].wt()&1))even=false;
        lower=1+int(even);estimated=guess();
        Alloc estimator(n,k,max(0,estimated-1));
        I work=min(estimator.full(false,8).cost,estimator.disjoint(true).cost);
        auto rounds=[&](int nrounds){
            if(r<=64)probe<1>(nrounds);
            else if(r<=128)probe<2>(nrounds);
            else if(r<=192)probe<3>(nrounds);
            else probe<4>(nrounds);
        };
        rounds(int(clamp<I>(work/150000,20,rule==1?1600:400)));
        if(rule>=2&&best>estimated&&work>16000000&&elapsed()<.04*limit){
            rounds(int(clamp<I>(work/100000,200,3500)));
            if(rule==3&&best>estimated+1&&work>500000000&&elapsed()<.04*limit)rounds(14000);
        }
        probe_time=elapsed();upper_after_probe=best;
    }
    template<int D>proj::Work part(const proj::Region&u,int i,proj::Split how,int t){
        proj::Matcher<D>matcher(u,best,false,
            [&](const Bits&x,int wt){announce(wt,x);},[&]{tick();});
        matcher.run(t,how);
        (void)i;
        return matcher.work;
    }
    void evaluate(proj::Frame&frame,proj::Price&price,int W, int kind=0){
        if(kind)frame.special+=10*kind;
        frame.print(W);stages++;projected++;
        int b=frame.b,count=int(frame.units.size()),credit=0;
        vector<int> level(count);
        double st=elapsed();
        while(lower<best){
            tick();
            int j=-1;proj::Quote next;double score=proj::none;
            for(int i=0;i<count;i++){
                auto&u=frame.units[i];auto&x=u.reg;
                if(level[i]>=u.credit)continue;
                auto z=price.layer(x.m,level[i],x.tail,x.even);
                if(z.ns>=proj::none)throw logic_error("infinite contracted price");
                double ratio=z.ns/(1+int(x.even));
                if(ratio<score){score=ratio;j=i;next=z;}
            }
            if(j<0)break;
            auto&x=frame.units[j].reg;
            int t=level[j];
            bool skip=t>=best;
            proj::Work a;
            if(!skip){
                if(x.out.size()<=64)a=part<1>(x,j,next.how,t);
                else a=part<2>(x,j,next.how,t);
            }
            usage+=a;tick();
            int gain=1+int(x.even);
            level[j]+=gain;credit+=gain;
            int d=(credit+b-1)/b;
            if(level[j]>x.m)d=n+1;
            if(even&&(d&1))d++;
            if(kind==2)d=(d>W?W+1+int(even):lower);
            lower=max(lower,min(d,best));
            cout<<"Y "<<j<<" "<<t<<" "<<next.how.mode<<" "<<next.how.p<<" "<<next.how.chunk<<" "
                <<skip<<" "<<a.builds<<" "<<a.probes<<" "<<a.encounters<<" "<<a.matches<<" "<<a.tests
                <<" "<<a.peak<<" "<<credit<<" "<<lower<<" "<<elapsed()<<"\n";
        }
        kernel_time+=elapsed()-st;
        if(lower<best&&lower<=W-int(kind==1))throw logic_error("projection not proved");
    }
    void extend(string variant,int B=6){
        if(k>128||n>256)throw runtime_error("extend requires k<=128, n<=256");
        bool timeout=false;
        bool border=variant.rfind("eq",0)==0;
        string mode=variant;
        if(border)variant="steady";
        bool uniform=variant=="uniform"||variant=="pb"||variant=="pbstar"||variant=="pathu";
        int how=variant=="pb"?2:variant=="colex"?0:variant=="anchor"?4:3;
        bool extra=variant=="nostair" || variant=="samebases" || variant=="eclassic" || variant=="eoptimal" || variant=="stdcolex" || variant=="refpb" || variant=="singlecut" || variant=="equalcut" || variant=="samemodel";
        bool route=extra||variant=="route"||variant=="quick"||variant=="short"||variant=="steady";
        if(variant=="pathu"||variant=="path"||variant=="pathplain")how=5;
        if(variant=="pbstar")how=7;
        if(variant=="all"||route)how=6;
        if(variant=="pathw")how=8;
        if(variant=="nostair")how=3;
        if(variant=="stdcolex")how=0;
        if(variant=="refpb")how=7;
        if(variant=="singlecut"||variant=="equalcut")how=5;
        if(variant=="equalcut")uniform=true;
        bool usepar=variant=="expanded"||variant=="auto"||variant=="colex"||variant=="anchor"||route||variant=="path"||variant=="all"||variant=="pathw";
        if(variant=="samemodel"||variant=="equalcut")usepar=false;
        if(!extra&&!usepar&&!uniform&&variant!="plain"&&variant!="pathplain")throw runtime_error("unknown projection method");
        try{
            sample_budget(variant=="short"?1:variant=="quick"?2:(extra||variant=="steady")?3:0);
            Packing mat(generator(),k);
            int duplicates=0;
            if(route){
                set<ac::Vec> distinct(mat.g.begin(),mat.g.end());
                duplicates=n-int(distinct.size());
            }
            while(lower<best){
                int target=min(best-1,max(lower,estimated+2+2*stages));
                if(even)target-=target&1;
                if(target<lower)throw logic_error("lower parity");
                double start=elapsed();
                Alloc estimator(n,k,target);I estimate=min(estimator.full(false,8).cost,estimator.disjoint(true).cost);
                bool adaptive=variant=="auto"||route;
                bool tiny=k<6||n-k<3||target<=2||n-k>149;
                if(variant=="samebases"||variant=="eclassic"||variant=="eoptimal"){
                    solve(mat,variant=="samebases"?"combined":variant=="eclassic"?"classic":"optimal",target,B);
                    continue;
                }
                if(mode!="eqforce"&&duplicates>=max(2,n/20)&&estimate<inf){
                    solve(mat,"optimal",target,B);continue;
                }
                if(tiny||(adaptive&&estimate<=600000&&mode!="eqforce")){
                    solve(mat,"classic",target,B);continue;
                }
                proj::Price model(n,k,how);
                int depth=route&&estimate<12000000?3:B;
                proj::Planner producer(mat,model,*this,seed+stages,target,depth,even,[&]{tick();});
                auto frame=producer.obtain(usepar,uniform);
                edge::Contract route2;
                if(border&&(mode=="eqforce"||mode=="eqtest"||estimate>18000000)){
                    edge::choose(producer,frame,route2,mode,*this,seed+stages);
                }
                plan_time+=elapsed()-start;tick();
                string fallback="classic";
                if(estimate>20000000)fallback="combined";
                double threshold=estimate*1.1+250000;
#if defined(__AVX512VPOPCNTDQ__)
                threshold=estimate*.40+250000;
#endif
                if(frame.units.empty()||(adaptive&&frame.cost>threshold&&!(mode=="eqforce"&&route2.chosen))){
                    cout<<"Z "<<variant<<" "<<estimate<<" "<<producer.plans<<" "<<producer.tried<<" "<<frame.cost<<" "<<fallback<<"\n";
                    solve(mat,fallback,target,B);
                }else{
                    cout<<"Z "<<variant<<" "<<estimate<<" "<<producer.plans<<" "<<producer.tried<<" "<<frame.cost<<" proj\n";
                    if(!route2.chosen)evaluate(frame,model,target);
                    else{
                        route2.print(target);
                        evaluate(frame,model,target,1);
                        if(lower<best&&lower<=target){
                            if(!route2.leaf.units.empty()){
                                if(!route2.small)throw logic_error("absent quotient prices");
                                evaluate(route2.leaf,*route2.small,target,2);
                            }else{
                                if(!route2.closed)throw logic_error("open residual");
                                lower=min(best,target+1);if(even&&(lower&1))lower++;
                                lower=min(lower,best);cout<<"K "<<lower<<" "<<elapsed()<<"\n";
                            }
                        }
                    }
                }
            }
        }catch(Done&){lower=best;}
        catch(Timeout&){timeout=lower<best;}
        if(!timeout&&best>n)throw logic_error("missing incumbent");
        cout<<"R "<<(timeout?"timeout":"exact")<<" "<<n<<" "<<k<<" "<<lower<<" "<<(best<=n?best:0)
            <<" "<<even<<" "<<stages<<" "<<bases<<" "<<checks<<" "<<upper_after_probe<<" "<<estimated
            <<" "<<completed+batch<<" "<<charged<<" "<<total_cost<<" "<<probe_time<<" "<<plan_time
            <<" "<<kernel_time<<" "<<elapsed()<<" "<<visits<<"\n";
    }
};
#ifndef EXTEND_LIBRARY
int main(int argc,char**argv){
    try{
        if(argc<5)throw runtime_error("extend H method seed seconds [origin] [B] [probe]");
        cout<<setprecision(12);
        double start=argc>5&&stod(argv[5])!=0?stod(argv[5]):now();U seed=stoull(argv[3]);
        auto s=make_unique<Extended>(argv[1],seed,start,stod(argv[4]));
        s->seed=seed;if(argc>7)s->precision=stoi(argv[7]);
        int b=argc>6?stoi(argv[6]):6;
        if(b<1||b>16)throw runtime_error("B");
        s->extend(argv[2],b);
    }catch(const exception&e){cerr<<e.what()<<endl;return 2;}
}
#endif
