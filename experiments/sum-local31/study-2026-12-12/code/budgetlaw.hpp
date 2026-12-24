#pragma once
#include <vector>
#include <cmath>
#include <numeric>
#include <algorithm>
#include <stdexcept>
namespace budgetlaw {
using std::vector;
struct Type {
    int p,c;
    double a,ln,xi,price;
    Type(int P, int C, double A) : p(P),c(C),a(A) {
        if(p<1||p>16||c<1||a<=0)throw std::logic_error("invalid block type");
        ln=std::log2(double((1<<p)-1));xi=1.-1./(1<<p);price=c*double(1<<(p-1));
    }
    double v(double x) const {
        return 1./(1.+std::exp2(std::min(1000.,x-ln)));
    }
    double entropy(double x) const {
        if(x<=0.)return 0.;
        if(x>=1.)return ln;
        return x*(ln-std::log2(x))-(1.-x)*std::log2(1.-x);
    }
};
struct Solution {
    vector<double> b,u;
    double F=0.,G=0.,D=0.,rate=0.,mix=0.,s=0.,mu=0.;
};
struct Curve {
    vector<Type> C;
    int L;
    double M=0.,K,r=0.,lambda=0.,cutoff=0.,E=0.;
    Solution exact,first;
    explicit Curve(const vector<Type>&types,double k):C(types),L(int(C.size())),K(k) {
        for(auto &t:C)M+=t.a*t.p;
        r=M-K;
        if(K<=0||r<=0)throw std::logic_error("invalid dimension in budget curve");
        double s0=0.,s1=64.,t0=0.,t1=64.;
        for(int it=0;it<65;it++){
            double s=(s0+s1)*.5,t=(t0+t1)*.5,h=0.,g=0.;
            for(auto &u:C){
                h+=u.a*u.entropy(u.v(s*u.price));
                g+=u.p*u.a*u.v(t*u.price)/u.xi;
            }
            if(h>r)s0=s;else s1=s;
            if(g>r)t0=t;else t1=t;
        }
        lambda=.5*(s0+s1);cutoff=.5*(t0+t1);
        vector<int> order(L);std::iota(order.begin(),order.end(),0);
        std::stable_sort(order.begin(),order.end(),[&](int a,int b){
            return C[a].price*C[a].xi/C[a].p<C[b].price*C[b].xi/C[b].p;
        });
        double x=r;first.b.resize(L);first.u.resize(L);
        for(int i:order){
            auto &u=C[i];double q=std::max(0.,std::min(u.a,x/u.p));x-=u.p*q;
            first.b[i]=q;first.u[i]=q*u.xi;
        }
        summarize(first);exact=relaxed(1.,lambda);E=std::max(0.,r-exact.G);
    }
    void summarize(Solution&v) const {
        v.F=v.G=v.D=0.;
        for(int j=0;j<L;j++){
            auto &u=C[j];double a=v.u[j],b=v.b[j];
            v.F+=u.a*u.entropy(a/u.a);
            if(b>0)v.G+=b*u.entropy(a/b);
            v.D+=a*u.price;
        }
        v.rate=r-v.G;
    }
    // Maximize mix*F+(1-mix)*G-s*D at a fixed allocation price.
    Solution relaxed(double mix,double s) const {
        Solution v;v.mix=mix;v.s=s;v.u.resize(L);v.b.resize(L);
        double lo=0.,hi=1.;
        for(int it=0;it<51;it++){
            double mu=.5*(lo+hi);v.mu=mu;
            double m=0.;
            for(int j=0;j<L;j++){
                auto &u=C[j];
                const double th=-std::expm1(-.693147180559945309417*mu*u.p);
                double p=u.v(s*u.price);
                if(p>=th){
                    v.b[j]=u.a;v.u[j]=p*u.a;
                }else {
                    const double h=u.ln+std::log2((1.-th)/th);
                    double fraction=u.v((s*u.price-(1.-mix)*h)/mix);
                    v.u[j]=fraction*u.a;
                    v.b[j]=std::min(u.a,v.u[j]/th);
                }
                m+=u.p*v.b[j];
            }
            if(m>r)lo=mu;else hi=mu;
        }
        summarize(v);return v;
    }
    Solution blended(double mix,double tau,bool aim_G=false) const {
        double lo=mix*cutoff,hi=lambda;
        Solution v;
        for(int it=0;it<42;it++){
            double s=.5*(lo+hi);v=relaxed(mix,s);
            double diff=aim_G?v.G-r+tau:(v.F-r)*mix+(v.G-r+tau)*(1.-mix);
            if(diff>0.)lo=s;else hi=s;
        }
        return v;
    }
    Solution solve(double tau) const {
        if(tau<=0.)return first;
        if(tau>=E)return exact;
        double lo=1.e-6,hi=1.;
        auto v=blended(lo,tau);
        if(v.F>=r)return blended(lo,tau,true);
        for(int it=0;it<31;it++){
            double t=.5*(lo+hi);v=blended(t,tau);
            if(v.F<r)lo=t;else hi=t;
        }
        return v;
    }
};
} // namespace budgetlaw
