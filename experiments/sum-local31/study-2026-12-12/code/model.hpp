#pragma once
#include "engine.hpp"
// Small two-layer policy. Teacher probabilities computed over actions of one state.
template<int D,int H=16>
struct Policy{
    static constexpr int P=H*(D+2);
    using Vec=array<float,D>;
    array<float,P> x{},m{},v{},g{};
    int step=0;
    Policy(U seed){
        mt19937_64 gen(seed);normal_distribution<float> z;
        for(int i=0;i<H;i++){
            for(int j=0;j<D;j++)x[i*(D+2)+j]=z(gen)*sqrt(1.0/D);
            x[i*(D+2)+D]=z(gen)*0.1;
            x[i*(D+2)+D+1]=z(gen)*sqrt(1.0/H);
        }
    }
    inline float forward(const Vec& a,float* y=nullptr)const{
        float s=0;
        for(int i=0;i<H;i++){
            const float* t=x.data()+i*(D+2);
            float h=t[D];for(int j=0;j<D;j++)h+=t[j]*a[j];
            float b=h>=0?h:h*.05f;
            if(y)y[i]=b;
            s+=t[D+1]*b;
        }return s;
    }
    void back(const Vec& a,const float* y,float e){
        for(int i=0;i<H;i++){
            int b=i*(D+2);float u=e*x[b+D+1]*(y[i]>=0?1.f:.05f);
            g[b+D+1]+=e*y[i];g[b+D]+=u;
            for(int j=0;j<D;j++)g[b+j]+=u*a[j];
        }
    }
    void update(float lr=.008f){
        step++; float rate=lr*sqrt(1.-pow(.999,step))/(1.-pow(.9,step));
        for(int i=0;i<P;i++){
            m[i]=.9f*m[i]+.1f*g[i]; v[i]=.999f*v[i]+.001f*g[i]*g[i];
            x[i]-=rate*m[i]/(sqrt(v[i])+1.e-7f);g[i]=0;
        }
    }
    template<int K> void group(const Vec* a,const int* w,float temperature){
        float pred[K],y[K][H],q[K];
        for(int i=0;i<K;i++)pred[i]=forward(a[i],y[i]);
        float maxp=*max_element(pred,pred+K),z=0,norm=0;
        int best=*min_element(w,w+K);
        for(int i=0;i<K;i++){
            z+=(pred[i]=expf(pred[i]-maxp));
            norm+=(q[i]=expf(float(best-w[i])/temperature));
        }
        for(int i=0;i<K;i++)back(a[i],y[i],pred[i]/z-q[i]/norm);
    }
    void dump(const char* label)const{
        cout<<"M "<<label<<" "<<D<<" "<<H<<" "<<step;for(float z:x)cout<<" "<<z;cout<<"\n";
    }
};
