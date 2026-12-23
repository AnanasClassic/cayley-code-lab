#pragma once
#include <vector>
#include <cmath>
#include <numeric>
#include <algorithm>
#include <stdexcept>
#include <limits>
#include <tuple>
// Each type specifies the Hamming weights of all NONZERO local messages.
// A whole block is either measured completely at zero or left free.
// This solves the continuous entropy problem under that restriction.
namespace mixlaw {
using std::vector;
inline double soft(double x){
    if(x>=0.)return 1./(1.+std::exp2(-x));
    double u=std::exp2(x);return u/(1.+u);
}
inline double h2(double x){
    return !(x>0.&&x<1.)?0.:-x*std::log2(x)-(1.-x)*std::log2(1.-x);
}
struct Tilt {
    double logZ,mean,ent,prob;
};
struct Type {
    int p,c,n,low;
    double a;
    vector<int> w;
    Type(int P,int N,double A,vector<int> W):p(P),c(N),n(N),a(A),w(std::move(W)){
        if(p<1||p>16||N<=0||a<=0||int(w.size())!=(1<<p)-1)throw std::logic_error("wrong block size");
        low=*std::min_element(w.begin(),w.end());
        if(low<=0||*std::max_element(w.begin(),w.end())>n||
           std::accumulate(w.begin(),w.end(),0LL)!=1LL*n*(1<<(p-1)))throw std::logic_error("wrong spectrum");
    }
    Tilt eval(double s) const {
        double z=0.,d=0.;
        for(int cost:w){
            double v=std::exp2(-s*(cost-low));z+=v;d+=(cost-low)*v;
        }
        double x=std::log2(z),l=x-s*low;
        return {l,low+d/z,x+s*(d/z),soft(l)};
    }
};
struct Solution {
    vector<double> b,u;
    double D=0.,F=0.,G=0.,J=0.,price=0.,mix=0.,s=0.,rate=0.;
};
struct Curve {
    vector<Type> C;
    int L;
    double M=0.,K,r=0.,lambda=0.,E=0.;
    Solution first;
    explicit Curve(const vector<Type>&types,double k):C(types),L(int(C.size())),K(k) {
        for(auto&t:C)M+=t.a*t.p;
        r=M-K;
        if(K<=0||r<=0)throw std::logic_error("invalid dimension in block curve");
        vector<int> order(L);std::iota(order.begin(),order.end(),0);
        std::stable_sort(order.begin(),order.end(),[&](int a,int b){
            return 1LL*C[a].n*C[b].p<1LL*C[b].n*C[a].p;
        });
        double x=r;first.b.resize(L);first.u.resize(L);
        for(int i:order){
            auto &u=C[i];double q=std::max(0.,std::min(u.a,x/u.p));x-=u.p*q;
            first.b[i]=q;first.u[i]=q*(1.-std::exp2(-u.p));
        }
        summarize(first,tilt(0.));
        double lo=0.,hi=64.;
        for(int it=0;it<58;it++){
            double s=.5*(lo+hi);auto T=tilt(s);double f=0.;
            for(int j=0;j<L;j++)f+=C[j].a*(h2(T[j].prob)+T[j].prob*T[j].ent);
            if(f>r)lo=s;else hi=s;
        }
        lambda=.5*(lo+hi);
    }
    vector<Tilt> tilt(double s)const{
        vector<Tilt> a; a.reserve(L);
        for(auto&c:C)a.push_back(c.eval(s));
        return a;
    }
    void summarize(Solution&v,const vector<Tilt>&T)const{
        v.F=v.G=v.D=v.J=0.;
        for(int j=0;j<L;j++){
            const double a=C[j].a,x=v.u[j],y=v.b[j],h=x*T[j].ent;
            v.F+=a*h2(x/a)+h;
            v.G+=(y>0?y*h2(x/y):0.)+h;
            v.D+=x*T[j].mean;v.J+=C[j].p*y;
        }
        v.rate=r-v.G;
    }
    // Maximize mix*F+(1-mix)*G-s*D at J=r.
    // Using price=(1-mix)*mu avoids loss of precision when mix approaches 1.
    Solution relaxed(double mix,double s) const {
        auto T=tilt(s);
        Solution v;v.mix=mix;v.s=s;v.u.resize(L);v.b.resize(L);
        auto eval=[&](double price){
            double m=0.;
            for(int j=0;j<L;j++){
                double a=C[j].a,h=C[j].p*price;
                double t=-std::expm1(-.693147180559945309417*h/(1.-mix));
                double q=T[j].prob,b=1.;
                if(q<t){
                    q=soft((T[j].logZ-h-(1.-mix)*std::log2(t))/mix);
                    b=std::min(1.,q/t);
                }
                v.u[j]=q*a;v.b[j]=b*a;m+=C[j].p*v.b[j];
            }
            return m;
        };
        double lo=0.,hi=1.;
        while(eval(hi)>r){if(hi>128.)throw std::logic_error("missing capacity price");hi*=2.;}
        for(int it=0;it<56;it++){
            double mid=.5*(lo+hi);
            if(eval(mid)>r)lo=mid;else hi=mid;
        }
        v.price=.5*(lo+hi);eval(v.price);summarize(v,T);
        return v;
    }
    Solution blended(double mix,double tau)const{
        double lo=0.,hi=std::max(lambda*1.1,.01);
        auto residual=[&](const Solution&v){return mix*(v.F-r)+(1.-mix)*(v.G-r+tau);};
        while(residual(relaxed(mix,hi))>0.){
            if(hi>128.)throw std::logic_error("missing weight price");
            hi*=2.;
        }
        Solution z;
        for(int it=0;it<44;it++){
            const double mid=.5*(lo+hi);z=relaxed(mix,mid);
            if(residual(z)>0.)lo=mid;else hi=mid;
        }
        return z;
    }
    Solution solve(double tau){
        if(tau<=0.)return first;
        tau=std::min(tau,r);
        double lo=1.e-7,hi=1.-1.e-8;
        auto y=blended(hi,r);
        E=std::max(0.,y.rate);
        if(tau>=E-1.e-7&&y.G>=r-tau-1.e-7&&y.F>=r-1.e-5)return y;
        auto x=blended(lo,tau);
        if(x.F>=r)return x;
        y=blended(hi,tau);
        if(y.F<r)return y;
        for(int it=0;it<30;it++){
            const double t=.5*(lo+hi);auto v=blended(t,tau);
            if(v.F<r)lo=t;else{hi=t;y=std::move(v);}
        }
        return y;
    }
};
} // namespace mixlaw
