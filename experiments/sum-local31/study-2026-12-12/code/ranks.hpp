// Compare genuinely different bounds on the number of ranks, with two free
// interior boundaries in the three-rank control. Use one finite cap for both.
#pragma once
#include "pairselect.hpp"
namespace proj::cost {
struct Ranges:Model{
    explicit Ranges(const Model& p):Model(p){}
    #include "range-solve.inc"
    Choice atmost(int limit)const{
        int lo=max(1,t-8),hi=min(8,t-1);
        limit=min(limit,hi-lo+1);
        Choice best;
        for(int i=lo;i+limit-1<=hi;i++){
            // Intervals shorter than limit are contained in an eligible longer
            // interval, and can be implemented by setting some cuts to 0 or H.
            Choice a=restricted(i,i+limit-1);
            if(a.price<best.price)best=a;
        }
        return best;
    }
    void orient(Choice&a,int fixed)const{
        if(!a.valid())return;
        double N[18]{};int H=m-t+1;
        for(int j=1;j<=t;j++)
            for(int y=0;y<a.b[j];y++)N[j]+=C(j+y-1,j-1)*C(m-j-y,t-j);
        a.price=0.;
        for(int j=1;j<t;j++){
            int x=a.b[j],y=a.b[j+1];
            if(!x||y==H){a.rule[j]=0;continue;}
            if(j>8||t-j>8||x<y)throw logic_error("ineligible edge");
            double L=C(j+x-1,j),R=C(m-j-y,t-j);
            double best=huge;int which=-1;
            for(int z=0;z<modes();z++){
                if(fixed&&(z!=2*(fixed-1)+int(R<L)))continue;
                double A=(z&1)?R:L,B=(z&1)?L:R;
                if(A>mem)continue;
                auto f=line(j,z,cls(A));
                double p=f.start+f.build*A+f.probe*B+f.pair*(N[j]-N[j+1]);
                if(p<best){best=p;which=z;}
            }
            if(which<0)throw logic_error("no orientation");
            a.price+=best;a.rule[j]=which;
        }
    }
};
inline Decision ranked(const Region&r,int t,int action,int D){
    if(action<50)return choose_plan(r,t,action,D);
    int m=r.m,c=r.c-int(r.even);
    Population pop(r,t);
    Decision d;d.predicted=pop.layers[t];d.atoms=pop.natom;d.residual=pop.leftover;
    Ranges md(Model{m,t,c,D,r.tail,3,MAXREC,d.predicted/C(m,t)});
    auto x=md;
    // 50/51 unrestricted volume vs 3; 52/53 analogous 4; 54/55 adaptive
    // price vs 3. 56/57 and 58/59 force incremental and histogram storage.
    // 60/61 unrestricted and capped three alone, for diagnostics.
    int h=(action-50)/2;
    if(h!=2)x.kind=0;
    Choice u,b;
    if(action!=61)u=x.restricted(1,t-1);
    if(action!=60)b=x.atmost(h==1?4:3);
    if(h!=2){
        int force=h==3?1:h==4?2:0;
        md.orient(u,force);md.orient(b,force);
    }
    // Both alternatives affect logged output to prevent dead-code elimination.
    int limited=action&1;
    auto q=limited?b:u;
    if(!q.valid()){
        // If a rank restriction is impossible, use the same unrestricted
        // alternative. The caller records the override as a distinct action.
        throw logic_error("infeasible rank restriction");
    }
    d.cuts=q;
    d.predicted=(limited?u:b).price;
    return d;
}
} // namespace proj::cost
