#pragma once
#include "mergecost.hpp"
namespace proj::cost {
// Reduce the admissible geometry, keeping the very same cost model,
// orientation choice, timing boundary and table implementations.
inline Choice price_shape(const Model&md,int domain){
    int m=md.m,t=md.t,H=m-t+1;
    double hits[18][MAXPOS+3]={};
    for(int j=1;j<=t;j++)
        for(int x=0;x<H;x++)hits[j][x+1]=hits[j][x]+C(j+x-1,j-1)*C(m-j-x,t-j);
    Choice best;
    auto edge=[&](Choice&a,int j){
        if(!a.valid())return;
        int x=a.b[j],y=a.b[j+1];
        if(!x||y==H)return;
        if(j>8||t-j>8||x<y){a.price=huge;return;}
        double u=C(j+x-1,j),v=C(m-j-y,t-j),valid=hits[j][x]-hits[j+1][y];
        double tmp=huge;int val=0;
        for(int r=0;r<md.modes();r++){
            double L=r&1?v:u,R=r&1?u:v;
            if(L>md.mem)continue;
            auto f=md.line(j,r,md.cls(L));
            double price=f.start+f.build*L+f.probe*R+f.pair*valid;
            if(price<tmp){tmp=price;val=r;}
        }
        a.rule[j]=val;a.price+=tmp;
    };
    if(domain==1||domain==3){
        CutPath b(m,t,100,md.mem);
        if(b.valid){
            Choice a;a.price=0.;
            for(int j=1;j<=t;j++)a.b[j]=(j<b.first)?H:b.b[j];
            for(int j=b.first;j<=b.last;j++)edge(a,j);
            best=a;
        }
    }
    if(domain==1&&best.valid())return best;
    // domain=0 single rank, 2 at most three consecutive ranks, 3 union.
    for(int j=max(1,t-8);j<=min(8,t-1);j++){
        Choice a;for(int u=1;u<=j;u++)a.b[u]=H;
        auto consider=[&](int last){
            a.price=0.;
            for(int u=j;u<=last;u++){edge(a,u);if(a.price>=best.price)return;}
            for(int u=last+1;u<t;u++)a.rule[u]=0;
            best=a;
        };
        consider(j);
        if(domain!=0&&j+1<t&&j<8){
            for(int y=1;y<H;y++){
                a.b[j+1]=y;a.b[j+2]=0;consider(j+1);
                if(y>1&&j+2<t&&j<7){a.b[j+2]=y-1;consider(j+2);}
            }
        }
    }
    return best;
}
struct Decision{
    Choice cuts;
    double predicted=0.;
    int residual=0,atoms=0,manual=0;
};
// 30 shape heuristic. 31 calibrated k-fixed. 32 calibrated V-optimal.
// 33 calibrated two/three-face. 34 union. 35 full sweep only.
// 36 fully calibrated uniform. 37 full. 38 small-layer shortcut.
// 39-41 full with unit, 2-pass, or only arrangement changes.
inline Decision choose_plan(const Region&r,int t,int action,int D){
    int m=r.m,c=r.c-int(r.even);
    if(action==43)action=(t<=5)?30:32;
    Decision d;d.predicted=C(m,t)/double(1u<<c);d.residual=c;d.atoms=m;
    if(action==30||(action==38&&t<=5)){
        int p=(t+1)/2;
        if((t&1)&&t<16&&m/2>=p&&C(m-m/2,p)<=MAXREC){d.manual=23;return d;}
        if(CutPath(m,t,100,MAXREC).valid){d.manual=25;return d;}
    }
    if(action!=36&&action!=39&&action!=40&&action!=41&&action!=42){
        Population z(r,t);
        d.residual=z.leftover;d.atoms=z.natom;d.predicted=z.layers[t];
    }
    int kind=action==35?2:action==39?0:action==40?1:3;
    Model md{m,t,c,D,r.tail,kind,MAXREC,d.predicted/C(m,t)};
    if(action==42)action=32;
    d.cuts=(action>=31&&action<=34)?price_shape(md,action-31):md.solve();
    if(action==41)for(int j=1;j<t;j++)d.cuts.rule[j]&=1;
    if(!d.cuts.valid())throw logic_error("infeasible plan");
    return d;
}
template<int D>
void invoke(Matcher<D>&v,int t,const Decision&d){
    if(d.manual)Sweep<D>(v).template apply<true>(t,d.manual%10,d.manual==23?(t+1)/2:100,
        d.manual==23?v.u.m/2:MAXREC,0,nullptr);
    else apply_plan(v,t,d.cuts);
}
}
