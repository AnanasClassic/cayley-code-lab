// Training measurements of a single merge on artificial uniformly random codes.
// The times exclude preparing the projection, include allocating both buffers,
// and check emitted minima and all operation counts for repeatability.
#include "joinimpl.hpp"
#include "sweep.hpp"
using namespace proj;
struct Case{int id,m,c,p,q,l,r,d;};
template<int D>
void measure(Case a,int pass){
    int m=a.m,c=a.c,t=a.p+a.q,k=m-c;
    mt19937_64 rnd(21795643117ULL+U(a.id));
    vector<Vec> g(k);
    for(int j=0;j<k;j++)g[j]=unit(j);
    for(int j=0;j<c+D*64;j++){
        Vec x=(Vec(rnd())<<64)|Vec(rnd());
        if(k<128)x&=unit(k)-1;
        g.push_back(x);
    }
    vector<int> idx(m);iota(idx.begin(),idx.end(),0);shuffle(idx.begin(),idx.end(),rnd);
    Region u(g,k,idx);
    if(u.even||u.c!=c||u.tail)throw logic_error("profile rank");
    int best0=0;Work got;
    for(int i=0;i<2;i++){
        int hist=i^((pass+a.id)&1),loops=0;
        double st=now(),spent;
        do{
            int best=m+64*D+1;Work val;
            {
                Matcher<D> v(u,best,false,[&](const Bits&x,int wt){
                    if(x.wt()!=wt)throw logic_error("profile wt");
                    best=min(best,wt);
                },[]{});
                if(hist)v.prefix(v.w,t,a.p,a.l,0,m-a.r);
                else Sweep<D>(v).template ordered<true>(v.w,t,a.p,a.l,0,m-a.r);
                val=v.work;
            }
            if(!loops&&!i){got=val;best0=best;}
            if(got.builds!=val.builds||got.probes!=val.probes||got.matches!=val.matches||best0!=best)
                throw logic_error("replica");
            got=val;++loops;
            spent=now()-st;
        }while(spent<.005&&loops<2000);
        cout<<a.id<<" "<<pass<<" "<<hist<<" "<<got.builds<<" "<<got.probes<<" "<<got.encounters<<" "<<got.matches<<" "<<best0<<" "<<spent<<" "<<loops<<"\n";
    }
}
int main(int argc,char**argv){
    cout<<setprecision(12);
    int task=argc>1?stoi(argv[1]):0,nt=argc>2?stoi(argv[2]):1;
    vector<Case> a;Case x;
    while(cin>>x.id>>x.m>>x.c>>x.p>>x.q>>x.l>>x.r>>x.d)if(x.id%nt==task)a.push_back(x);
    for(int pass=0;pass<3;pass++){
        shuffle(a.begin(),a.end(),mt19937(434387+pass));
        for(auto c:a){
            if(c.d==1)measure<1>(c,pass);
            else measure<2>(c,pass);
        }
        cout<<flush;
    }
}
