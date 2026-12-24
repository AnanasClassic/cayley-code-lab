#pragma once
// A common ordering of all coordinates, no automorphism hypothesis.
// a starts partition the circle. An origin after the last maximum of
// a*prefix_weight - position_in_blocks * total_weight has all prefix
// weights at most floor((h W - [j+h<a])/a).
namespace arc {
using namespace proj;
struct Segment {
    int a=0, b=0, start=0, m=0, top=0, n=0, W=0, rule=0;
    int pos(int i)const{return (start+i)*n/a-start*n/a;}
    int strict(int h)const{return rule!=2 && start+h<a;}
    int cap(int h)const{return (h*W-strict(h))/a;}
    int lower(int t)const{return (a*t+strict(b)+b-1)/b;}
    band::Bounds bound(int t)const{
        band::Bounds z(m,t);
        if(rule!=1){
            // The h-th endpoint precedes the (v+1)-st selected position if
            // the first h blocks must have at most v ones.
            for(int h=1;h<b;h++)z.atmost(min(m,pos(h)),cap(h));
            z.normalize();
        }
        return z;
    }
    Segment()=default;
    Segment(int n_,int W_,int a_,int b_,int start_,int maxlen)
       :a(a_),b(b_),start(start_),n(n_),W(W_){
        m=min(pos(b),maxlen);top=cap(b);
    }
    double bill(int bits,int tail,int D,bool even=false,bool thin=false)const{
        if(top>16||top<0||m<=top||bits>MAXC||tail>MAXTAIL)return none;
        double v=2800.;
        int x=top-(even&&(top&1));
        for(int t=x;t>=0;t-=1+int(even)){
            band::Cut c(bound(t));
            v+=c.bill(bits-int(even),tail,D);
            if(v>=none)return none;
            if(thin)break;
        }
        return v;
    }
};
struct Choice{
    Frame root;
    vector<Segment> segs;
    vector<int> order;
    int a=0,W=0,rule=0;
    double predicted=none;
    bool valid()const{return a>0;}
    void header()const{
        cout<<"AR "<<a<<" "<<rule;
        for(auto&h:segs)cout<<" "<<h.b<<" "<<h.rule;
        for(int j:order)cout<<" "<<j+1;
        cout<<"\n";
    }
    int bound(const vector<int>&levels)const{
        int d=W+1;
        for(int j=0;j<a;j++)d=min(d,segs[j].lower(levels[j]));
        return d;
    }
};
struct Layout{
    vector<Segment> seg;
    double cost=0.;
};
inline Choice build(Planner&p,int horizon,int rule,bool fixed=false){
    Choice best;
    int n=p.n,k=p.k,W=p.W;
    if(W<1||k<2||n>256||k>128)return best;
    int lo=max({3,k-1,n-128}),hi=min({k+21,n-1,MAXPOS});
    if(lo>hi)return best;
    vector<Layout> menu;
    for(int a=2;a<=min(horizon,n);a++){
        p.tick();
        Layout flexible;flexible.seg.resize(a);
        vector<double> scores(a,none);
        for(int b=1;b<a;b++){
            if((n*b+a-1)/a<lo)continue;
            if((b-1)*n/a>=hi||(b*W-1)/a>16)break;
            Layout trial;
            for(int j=0;j<a;j++){
                Segment x(n,W,a,b,j,hi);
                if(x.m<lo||x.m<=x.pos(b-1))continue;
                double u=x.bill(max(0,x.m-k),max(0,k-x.m),1+(n-x.m>64),false,true);
                if(u>=none)continue;
                trial.cost+=u;trial.seg.push_back(x);
                if(u<scores[j])scores[j]=u,flexible.seg[j]=x;
            }
            if(fixed&&int(trial.seg.size())==a)menu.push_back(move(trial));
        }
        if(!fixed&&*max_element(scores.begin(),scores.end())<none){
            flexible.cost=accumulate(scores.begin(),scores.end(),0.);
            menu.push_back(move(flexible));
        }
    }
    stable_sort(menu.begin(),menu.end(),[](auto&x,auto&y){return x.cost<y.cost;});
    vector<int> perm(n);iota(perm.begin(),perm.end(),0);
    int tried=0;
    for(auto&layout:menu){
        if(best.valid()&&(layout.cost>=best.predicted||tried>=6))break;
        ++tried;
        int a=layout.seg.size();
        for(int rep=0;rep<4;rep++){
            shuffle(perm.begin(),perm.end(),p.rng);
            Choice sol;sol.W=W;sol.a=a;sol.order=perm;sol.segs=layout.seg;
            auto&F=sol.root;F.special=6;F.cost=0.;F.units.reserve(a);
            for(auto&x:sol.segs){
                vector<int> v;
                Basis B;
                for(int h=0;h<x.m;h++){
                    int u=perm[(x.start*n/a+h)%n];v.push_back(u);B.insert(p.mat.g[u]);
                }
                if(k-B.rank>MAXTAIL||x.m-B.rank>MAXC)break;
                if(x.m>=k+5&&B.rank<k&&rep<3)break;
                proj::Region R(p.mat.g,k,v);
                double y=x.bill(R.c,R.tail,1+(n-x.m>64),R.even);
                F.cost+=y;
                if(F.cost>=best.predicted)break;
                int q=x.top+1;
                if(R.even&&(q&1))q++;
                if(q>x.m+1)break;
                F.units.push_back({move(R),q});
                F.b=max(F.b,x.b);
            }
            p.tick();
            if(int(F.units.size())==a){
                sol.predicted=F.cost;best=move(sol);break;
            }
            if(F.cost>=best.predicted)break;
        }
    }
    if(!best.valid()||rule==0)return best;
    // Controls keep the selected geometry and the execution kernel unchanged.
    // Fall back to the original band only where a relaxed table would not fit.
    for(int j=0;j<best.a;j++){
        auto &x=best.segs[j];
        auto &unit=best.root.units[j];auto &r=unit.reg;
        Segment y=x;y.rule=rule;y.top=y.cap(y.b);
        int q=y.top+1;
        if(r.even&&(q&1))q++;
        if(q<=r.m+1&&y.bill(r.c,r.tail,1+(n-r.m>64),r.even)<none){
            x=y;unit.credit=q;
        }
    }
    best.rule=rule;
    return best;
}
}
