#pragma once
// An exact cover by consecutive unions of disjoint pieces. No invariance is
// assumed. A positive integer demand on each piece sums to W. If all the
// weak-prefix, strictly subterminal layers miss a word of weight <=W,
// all piece weights are prescribed (the successor step is coprime to a).
namespace budget {
using namespace proj;
constexpr int MAXA=36;
struct Scheme{
    int n=0,W=0,a=0,b=0,last=-1,rate=0;
    int pos[MAXA+1]{},req[MAXA+1]{},width[MAXA]{},discard[MAXA]{};
    double charge=none;
    int prefix(int j,int r)const{
        int u=j+r;
        return pos[u%a]-pos[j]+n*(u>=a);
    }
    int want(int j,int r)const{
        int u=j+r;
        return req[u%a]-req[j]+W*(u>=a);
    }
    int target(int j)const{return want(j,b);}
    int threshold(int j)const{return target(j)+int(last==j);}
    bool setup(int N,int K,int goal,int h,int step,int slope,int extra){
        n=N;W=goal;a=h;b=step;rate=slope;
        for(int j=0;j<=a;j++){
            req[j]=W*j/a;
            pos[j]=(n*j-slope*((W*j)%a)+a/2)/a;
            if(j&&(pos[j]<=pos[j-1]||req[j]<=req[j-1]))return false;
        }
        int lo=max({3,K-1,n-128}),hi=min({n-1,K+extra,MAXPOS});
        for(int j=0;j<a;j++){
            int t=target(j);
            width[j]=min(hi,prefix(j,b));
            if(width[j]<lo||width[j]<=prefix(j,b-1)||width[j]<=t||t>17)return false;
            discard[(j+b-1)%a]=prefix(j,b)-width[j];
        }
        return true;
    }
    band::Bounds bound(int j,int t,int variant=0)const{
        int m=width[j];bool final=t==target(j);
        band::Bounds z(m,t);
        // 1 removes the proper prefixes only in the first phase.
        // 2 keeps the original first phase and removes exact counts at equality.
        // 3 removes both. The terminal layer still occurs once only.
        if(!final&&!(variant&1))
            for(int r=1;r<b;r++)z.atmost(prefix(j,r),want(j,r));
        if(final&&!(variant&2)){
            for(int r=1;r<=b;r++){
                int end=prefix(j,r),y=want(j,r),gap=discard[(j+r-1)%a];
                z.atleast(end-gap,y);
                if(r<b)z.atmost(end,y);
            }
        }
        z.normalize();return z;
    }
    double bill(int j,int t,int bits,int tail,int method,int calib)const{
        if(t<0||t>16||bits<0||bits>MAXC||tail>MAXTAIL)return none;
        int d=1+(n-width[j]>64);
        band::Cut c(bound(j,t,method));
        if(!c.ok)return none;
        if(!calib||t<2)return c.bill(bits,tail,d);
        double value=1200.,density=1./(1<<bits);
        for(int h=0;h<c.nt;h++){
            auto z=c.term[h];int p=z.l<=z.r?z.j:t-z.j;
            int L=int(min(z.l,z.r));I R=max(z.l,z.r);
            if(!L)throw logic_error("empty build");
            auto f=cost::tariff(bits,d,p,t-p,tail,1,cost::scale(L),density);
            value+=f.start+f.build*L+f.probe*R;
        }
        value+=c.pairs*density*(d==1?4.7:5.8)*(1+.4*((1<<tail)-1));
        return value;
    }
    bool rough(int k,int cal){
        double frontier=none;charge=0.;
        for(int j=0;j<a;j++){
            int bits=max(0,width[j]-k),tail=max(0,k-width[j]);
            int t=target(j);
            charge+=bill(j,t-1,bits,tail,0,cal)+3600.;
            if(charge>=none)return false;
            double v=bill(j,t,bits,tail,0,cal);
            if(v<frontier){frontier=v;last=j;}
        }
        charge+=frontier;
        return last>=0&&charge<none;
    }
};
struct Choice{
    Frame root;
    Scheme s;
    vector<int> order;
    int ablate=0;
    double predicted=none;
    bool valid()const{return s.a>0;}
    void header()const{
        cout<<"IN "<<s.a<<" "<<s.b<<" "<<s.last<<" "<<ablate;
        for(int j=0;j<s.a;j++)cout<<" "<<s.req[j]<<" "<<s.pos[j]<<" "<<s.width[j];
        for(int j:order)cout<<" "<<j+1;
        cout<<"\n";
    }
    int lower(const vector<int>&L)const{
        int answer=s.W+1;
        for(int j=0;j<s.a;j++){
            if(L[j]>=root.units[j].credit)continue;
            int y=s.target(j);
            answer=min(answer,(L[j]*s.W+y-1)/y);
        }
        return answer;
    }
};
inline Choice build(Planner&p,int horizon,int ablate,int cal,int div,int extra){
    int n=p.n,k=p.k,W=p.W;
    Choice best;
    if(W<2||k<2||n>256||k>128)return best;
    vector<Scheme> menu;
    for(int a=2;a<=min({horizon,W,n,MAXA});a++){
        p.tick();
        if(div==1&&W%a)continue;
        for(int b=1;b<a;b++){
            if(gcd(a,b)!=1||(b-1)*n/a>=k+extra||((b*n+a-1)/a)<max(k-1,n-128)||((b*W+a-1)/a)>17)continue;
            for(int slope:{0,2,4,6}){
                if(slope&&(!(W%a)||div==2))break;
                Scheme s;
                if(s.setup(n,k,W,a,b,slope,extra)&&s.rough(k,cal))menu.push_back(s);
            }
        }
    }
    stable_sort(menu.begin(),menu.end(),[](auto&x,auto&y){return x.charge<y.charge;});
    vector<int> order(n);iota(order.begin(),order.end(),0);
    int tried=0;
    for(auto&s:menu){
        if(best.valid()&&(s.charge>=best.predicted||tried>=5))break;
        ++tried;
        for(int rep=0;rep<4;rep++){
            shuffle(order.begin(),order.end(),p.rng);
            Choice sol;sol.order=order;sol.s=s;
            Frame&f=sol.root;f.b=s.b;f.special=7;f.cost=0.;f.units.reserve(s.a);
            for(int j=0;j<s.a;j++){
                vector<int> u;Basis v;
                for(int h=0;h<s.width[j];h++){
                    int id=order[(s.pos[j]+h)%n];u.push_back(id);v.insert(p.mat.g[id]);
                }
                if(s.width[j]-v.rank>MAXC||k-v.rank>MAXTAIL)break;
                if(v.rank<k&&rep<3&&s.width[j]>=k+6)break;
                proj::Region R(p.mat.g,k,u);
                int q=s.threshold(j);
                if(R.even&&(q&1))q++;
                if(q>s.width[j]+1)break;
                f.cost+=3600.;
                for(int t=0;t<q;t+=1+int(R.even))f.cost+=s.bill(j,t,R.c-int(R.even),R.tail,0,cal);
                if(f.cost>=best.predicted)break;
                f.units.push_back({move(R),q});
            }
            p.tick();
            if(int(f.units.size())==s.a){
                sol.predicted=f.cost;best=move(sol);break;
            }
            if(f.cost>=best.predicted)break;
        }
    }
    if(best.valid())best.ablate=ablate;
    return best;
}
}
