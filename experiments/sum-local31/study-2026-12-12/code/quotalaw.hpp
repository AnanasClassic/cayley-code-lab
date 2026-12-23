#pragma once
#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <vector>
#include <numeric>
// n_c is the number of distinct representatives of multiplicity c.
// b_c is the number of those left outside the information coordinates.
// Every change of basis is still performed on the original code.
namespace allocation{
using std::vector;
inline double h(double p){
    return p<=0.||p>=1.?0.:-p*std::log2(p)-(1-p)*std::log2(1-p);
}
struct Law{
    int dim,size,mode,cap;
    double lambda=0.,scale=0.,typ=0.,delta=0.;
    vector<int> m,active,q;
    vector<double> prob,score,leave;
    explicit Law(const vector<int>& count,int k,int policy=8,int adj=0):
        dim(k),size(std::accumulate(count.begin(),count.end(),0)),mode(policy),cap(adj),m(count),q(count.size()),
        prob(count.size()),score(count.size()),leave(count.size()){
        if(count.empty()||count[0]||dim<1||dim>size)throw std::logic_error("quota input");
        for(int i=1;i<int(m.size());i++)if(m[i]>0)active.push_back(i);
        if(k==size){q=m;return;}
        const int r=size-dim;
        double lo=0.,hi=64.;
        for(int t=0;t<70;t++){
            double x=(lo+hi)*.5,bits=0.;
            for(int j:active)bits+=m[j]*h(1./(1.+std::exp2(std::min(950.,j*x))));
            if(bits>r)lo=x;else hi=x;
        }
        lambda=.5*(lo+hi);
        for(int j:active){
            double p=1./(1.+std::exp2(std::min(950.,j*lambda)));
            prob[j]=p;typ+=m[j]*p;delta+=m[j]*p*j;
        }
        // A nonzero correction is an explicitly separate finite-size heuristic.
        double shift=(mode==13?std::min(.9*typ/size,cap*.25/k):0.);
        for(int j:active){
            score[j]=mode==12?1.:(mode==14?std::pow(prob[j],cap/100.):std::max(0.,prob[j]-shift));
        }
        auto sum=[&](double z){
            double a=0.;for(int j:active)a+=m[j]*std::min(1.,z*score[j]);return a;
        };
        lo=0.;hi=1.;
        while(sum(hi)<r-1.e-10&&hi<1.e80)hi*=2.;
        if(sum(hi)<r-1.e-8){
            for(int j:active)score[j]=std::max(score[j],1.e-12);
            hi=1.e13;
        }
        for(int t=0;t<82;t++){
            double mid=(lo+hi)*.5;
            if(sum(mid)<r)lo=mid;else hi=mid;
        }
        scale=(lo+hi)*.5;
        int n=0;vector<int> order;
        for(int j:active){
            leave[j]=m[j]*std::min(1.,scale*score[j]);
            q[j]=m[j]-int(std::floor(leave[j]));
            if(q[j])order.push_back(j);
            n+=q[j];
        }
        std::stable_sort(order.begin(),order.end(),[&](int i,int j){
            return leave[i]-std::floor(leave[i])>leave[j]-std::floor(leave[j]);
        });
        if(n<k||n>k+int(order.size()))throw std::logic_error("quota rounding");
        for(int j=0;j<n-k;j++)--q[order[j]];
    }
};
}
