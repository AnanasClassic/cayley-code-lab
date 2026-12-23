#pragma once
#include <algorithm>
#include <array>
#include <cmath>
#include <stdexcept>
#include <vector>

// The loss is the integral of the incumbent on [1,T] in d(log t).
// During one action, P(the new offers all exceed j by t+s) = exp(-rate[j]*s).
namespace logarea {
using std::vector;
constexpr int K=128;
struct Block {
    double span, rho, mass;
    Block(double a,double b):span(b-a),rho(a>=1 ? span/a : 0.),mass(std::log1p(rho)){
        if(!(span>0) || (a<1 && b>1) || rho>.06) throw std::invalid_argument("invalid interval");
    }
    // Integral of (1-exp(-x*u))*rho/(1+rho*u) du, u in [0,1].
    // Use Gauss-Legendre on the smooth part. In the boundary layer expand only
    // the rational factor; its integrated remainder is <= rho^13 / 13.
    double gain(double x,double miss) const {
        if(rho==0 || x==0) return 0.;
        if(x<3.) {
            static constexpr double z[]={.019855071751231884,.10166676129318663,
                .2372337950418355,.4082826787521751,.5917173212478249,
                .7627662049581645,.8983332387068134,.9801449282487681};
            static constexpr double weights[]={.05061426814518813,.11119051722668724,
                .15685332293894365,.18134189168918099,.18134189168918099,
                .15685332293894365,.11119051722668724,.05061426814518813};
            double s=0.;
            for(int i=0;i<8;i++)s+=weights[i]*(-std::expm1(-x*z[i]))/(1+rho*z[i]);
            return rho*s;
        }
        double moment=(1.-miss)/x, sum=moment, power=1.;
        for(int p=1;p<12;p++){
            moment=(p*moment-miss)/x;
            power*=-rho; sum+=power*moment;
        }
        return mass-rho*sum;
    }
};

struct Offer {
    int id;
    vector<double> rate; // j = floor, ... , initial_record - 1
};
inline bool dominates(const Offer& a,const Offer& b){
    for(size_t j=0;j<a.rate.size();j++)if(a.rate[j]<b.rate[j])return false;
    return true;
}
inline void insert(vector<Offer>& pool,Offer a){
    for(auto& q:pool)if(dominates(q,a))return;
    pool.erase(std::remove_if(pool.begin(),pool.end(),[&](const Offer& q){return dominates(a,q);}),pool.end());
    pool.push_back(std::move(a));
}
struct Plan {
    int lower=1, upper=1;
    vector<Offer> pool;
    std::array<double,K+1> knots{};
    // dv[i][j-lower] = V_i(j+1)-V_i(j).
    std::array<vector<double>,K+1> dv;
    vector<double> maxima;
    vector<int> actions;
    // For a fixed starting weight all actions share the no-improvement value.
    // Maximize the gain over it, preserving accuracy near probability zero.
    int solve(const Block& b, const vector<double>& next, int width, vector<double>* out=nullptr){
        if(width<1||width>upper-lower||pool.empty())throw std::logic_error("state outside plan");
        std::fill(maxima.begin(),maxima.begin()+width,-1.);
        for(auto& choice:pool){
            double gain=0.;
            for(int j=0;j<width;j++){
                double x=choice.rate[j]*b.span;
                double hit=-std::expm1(-x);
                gain+=b.gain(x,1.-hit)+hit*next[j];
                if(gain>maxima[j]){
                    maxima[j]=gain;
                    actions[j]=choice.id;
                }
            }
        }
        if(out){
            out->resize(width);
            for(int j=0;j<width;j++){
                double v=b.mass+next[j]-(maxima[j]-(j?maxima[j-1]:0.));
                if(v < -1e-8 || !std::isfinite(v))throw std::logic_error("non-monotone value");
                (*out)[j]=std::max(0.,v);
            }
        }
        return actions[width-1];
    }
    void build(double horizon){
        int width=upper-lower;
        if(width<=0 || pool.empty() || !(horizon>1 && horizon<=1000))throw std::invalid_argument("empty plan");
        for(const auto& a:pool)if(int(a.rate.size())!=width)throw std::logic_error("rate count");
        maxima.resize(width);actions.resize(width);
        dv[K].assign(width,0.);
        knots[0]=1.;knots[K]=horizon;
        for(int i=1;i<K;i++)knots[i]=std::exp(std::log(horizon)*i/K);
        for(int i=K-1;i>=0;i--)
            solve(Block(knots[i],knots[i+1]),dv[i+1],width,&dv[i]);
    }
    // Use the actual time left in the current block, not the nominal full block.
    int pick(int w,double t,double& end){
        int i=int(std::upper_bound(knots.begin(),knots.end(),t)-knots.begin());
        if(i>K)throw std::logic_error("after horizon");
        end=knots[i];
        return solve(Block(t,end),dv[i],w-lower);
    }
};
}
