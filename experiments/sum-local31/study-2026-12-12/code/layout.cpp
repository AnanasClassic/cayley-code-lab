// Fixed projections. Each invocation scans all joins and lifts for one layer.
// The input rank, projection, coordinate order, filters and memory limits are identical.
#include "joinimpl.hpp"
#include "layoutchoose.hpp"
using namespace proj;
struct Task{
    int t=0,mode=0,p=0,B=0,l=0,emit=0;
    int b[18]{};
};
template<int D>void flex(Matcher<D>&v,Task&a){
    int m=v.u.m,t=a.t;
    if(a.b[1]!=m-t+1||a.b[t]!=0)throw logic_error("endpoints");
    Point mirror[MAXPOS];
    for(int j=0;j<m;j++)mirror[j]=v.w[m-1-j];
    for(int j=1;j<t;j++){
        if(a.b[j]<a.b[j+1])throw logic_error("monotone cut");
        if(a.b[j]==0||a.b[j+1]==m-t+1)continue;
        int nl=j+a.b[j]-1,nr=m-j-a.b[j+1];
        if(choose_sat(nl,j)<=choose_sat(nr,t-j))v.prefix(v.w,t,j,nl,0,m-nr);
        else v.prefix(mirror,t,t-j,nr,-1,m-nl);
    }
}
inline double threadtime(){
    timespec q{};clock_gettime(CLOCK_THREAD_CPUTIME_ID,&q);
    return q.tv_sec+q.tv_nsec*1e-9;
}
template<int D>void trial(Cover&s,Region&r,Task a,double mintime,int maxrepeat){
    if(r.even&&(a.t%2))throw logic_error("empty known odd layer");
    Work total{};
    int reps=0,answer=-1,updates=0;
    Bits sol;cost::Decision cut;
    if(a.mode>=100)cut=cost::choose_plan(r,a.t,a.mode-100,D);
    double wall0=now(),cpu0=threadtime(),cpu=0,wall=0;
    do{
        int best=s.n+1;
        {
            Matcher<D>v(r,best,a.emit,[&](const Bits&x,int w){
                s.verify(x,w);updates++;
                if(w<best){best=w;sol=x;}
                if(a.emit){
                    cout<<"X ";
                    for(int j=0;j<s.n;j++)cout<<int(x.at(j));
                    cout<<"\n";
                }
            },[&]{s.tick();});
            if(a.mode>=30){
                if(a.mode<100)cut=cost::choose_plan(r,a.t,a.mode,D);
                cost::invoke(v,a.t,cut);
            }else if(a.mode>=20)Sweep<D>(v).template apply<true>(a.t,a.mode%10,a.p,a.B,a.l,a.b);
            else if(a.mode>=10)Sweep<D>(v).template apply<false>(a.t,a.mode%10,a.p,a.B,a.l,a.b);
            else if(a.mode==1)v.anchored(a.t,a.p,a.B,a.l);
            else if(a.mode==2)v.classic(a.t,a.p,a.l);
            else if(a.mode==6)flex(v,a);
            else v.run(a.t,Split{a.mode,a.p,a.B});
            const auto&x=v.work;
            if(!reps){total=x;answer=best;}
            else if(answer!=best||x.builds!=total.builds||x.probes!=total.probes||
                x.matches!=total.matches||x.tests!=total.tests||x.encounters!=total.encounters||x.peak!=total.peak)throw logic_error("replay");
        }
        reps++;cpu=threadtime()-cpu0;wall=now()-wall0;
    }while(reps<maxrepeat&&wall<mintime);
    if(a.mode>=30){
        cout<<"A "<<cut.manual<<" "<<cut.atoms<<" "<<cut.residual<<" "<<cut.predicted<<" "<<cut.cuts.price;
        for(int j=1;j<=a.t;j++)cout<<" "<<cut.cuts.b[j];
        for(int j=1;j<a.t;j++)cout<<" "<<cut.cuts.rule[j];
        cout<<"\n";
    }
    cout<<"Y "<<r.m<<" "<<r.c<<" "<<r.tail<<" "<<int(r.even)<<" "<<a.t<<" "<<a.mode<<" "<<a.p<<" "<<a.B<<" "<<a.l
        <<" "<<total.builds<<" "<<total.probes<<" "<<total.encounters<<" "<<total.matches<<" "<<total.tests<<" "
        <<total.peak<<" "<<updates<<" "<<answer<<" "<<wall<<" "<<cpu<<" "<<reps;
    if(answer<=s.n)for(int i=0;i<s.n;i++)if(sol.at(i))cout<<" "<<i+1;
    cout<<"\n";
}
int main(int argc,char**argv){
    try{
        if(argc!=5)throw runtime_error("joinfair H seed minTime maxRepeat < tasks");
        auto v=make_unique<Cover>(argv[1],stoull(argv[2]),now(),360.);
        auto g=v->generator();cout<<setprecision(12);
        Task a;int m;
        while(cin>>m>>a.t>>a.mode>>a.p>>a.B>>a.l>>a.emit){
            if(m<2||m>v->n||a.t<2||a.t>16||a.t>m||a.p<0||a.B<0||a.l<0||a.l>=m)throw runtime_error("invalid task");
            vector<int>u(m);
            for(int &x:u)if(!(cin>>x))throw runtime_error("positions");
            if(a.mode<30&&a.mode%10==6)for(int i=1;i<=a.t;i++)if(!(cin>>a.b[i]))throw runtime_error("thresholds");
            Region r(g,v->k,u);
            if(v->n-m<=64)trial<1>(*v,r,a,stod(argv[3]),stoi(argv[4]));
            else trial<2>(*v,r,a,stod(argv[3]),stoi(argv[4]));
        }
        if(!cin.eof())throw runtime_error("input format");
    }catch(const Timeout&){cerr<<"time limit"<<endl;return 3;}
    catch(const exception&e){cerr<<e.what()<<endl;return 2;}
}
