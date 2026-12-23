// Check-separable dual ascent on the remaining syndrome.
// For integer coefficients l_cv and scale Q, the lower bound is
// sum_v min(0,Q-sum_c l_cv) + sum_c min_{local parity s_c} sum_v l_cv*x_v.
// No convergence or sign hypothesis is needed to validate a bound.
#pragma once
#include <algorithm>
#include <array>
#include <cstdlib>
#include <stdexcept>
#include <cstdint>
using namespace std;
struct Diffusion {
    static constexpr int M=768,N=2048,Q=128,LIM=8192,INF=1<<20;
    struct Line {int v[8];};
    struct Cell {int val[8];};
    int rhs[M],cash[N+1],m,n,L;
    Line h[M];
    Cell y[M];
    int scale=Q;
    long long ops=0;
    int rows[M],best=0;
    int term[M];
    template<int D> inline int cycle(int c,int fraction,int damping,int strategy){
        int vals[D]{};
        int w=0,u=INF,a=INF,i=-1;
        auto& edges=h[c].v;
        auto& z=y[c].val;
        for(int j=0;j<D;j++){
            int v=edges[j];
            int b=cash[v]+z[j];
            vals[j]=b;
            int k=abs(b);
            int l=min(a,max(u,k));
            if(k<u)i=j;
            u=min(u,k);a=l;
            w|=int(b<0)<<j;
        }
        if(u>=INF){
            if(rhs[c])return INF;
            return 0;
        }
        int odd=((__builtin_popcount(w)&1)!=rhs[c]);
        if(a>=INF)a=u+2*scale;
        int f=min(LIM,((a-u)*fraction+128)>>8);
        int d=min(LIM,odd?u+f:f);
        w^=(1-odd)<<i;
        int neg=0,least=INF,total=0;
        for(int j=0;j<D;j++){
            int v=edges[j];
            if(v==N)continue;
            int p=(w>>j)&1;
            int yy=d-(p?2*d:0);
            if(strategy){
                int t=vals[j];
                int x=(t+((t<0)?-1:1)*(odd?1:-1)*(i==j?a:u))/2;
                if(strategy==1)yy=x;
                if(strategy==2)yy=(x+yy)/2;
            }
            if(damping!=256)yy=z[j]+(((yy-z[j])*damping+128)>>8);
            yy=max(-LIM,min(yy,LIM));
            cash[v]=vals[j]-yy;
            z[j]=yy;
            total+=min(0,yy);
            neg+=yy<0;
            least=min(least,abs(yy));
        }
        return total+((rhs[c]^(neg&1))?least:0);
    }
    template<int D> int one(int frac,int damp,int strategy,int turn,int order){
        int value=0;
        for(int v=0;v<m;v++){
            int c=rows[((order&2)&&(turn&1))?(m-1-v):v];
            int t=cycle<D>(c,frac,damp,strategy);
            if(t==INF)return INF;
            term[c]=t;
            value+=t;
        }
        for(int v=0;v<n;v++)value+=min(0,cash[v]);
        ++ops;
        return value;
    }
    void init(int order){
        int count=0;
        for(int v=0;v<n;v++)cash[v]=scale;
        cash[N]=INF;
        for(int c=0;c<m;c++){
            rows[c]=c;
            if((order&1)&&rhs[c])swap(rows[c],rows[count++]);
            y[c]=Cell{};term[c]=0;
        }
        best=0;
    }
    int solve(int b,int loops,int frac,int damp,int strategy,int order,int *trace=nullptr){
        init(order);
        for(int r=0;r<loops;r++){
            int current=one<8>(frac,damp,strategy,r,order);
            best=max(best,current);
            if(trace)trace[r]=best;
            if(best>b*scale)return best;
        }
        return best;
    }
};
