// Orbit certificates and the affine image of the unused weight.
// Work only with a block shift verified to preserve the input code.
#pragma once
namespace orbit {
using namespace ac;
using proj::Frame;
using proj::Region;
using proj::Planner;
using proj::none;
inline int move_by(int j,int z,int d=1){
    return j-j%z+(j%z+d)%z;
}
inline bool automorphism(const vector<Vec>&g,const Code&src,int z){
    if(z<2||src.n%z)return false;
    for(const Bits&h:src.h){
        Vec v=0;
        for(int j=0;j<src.n;j++)if(h.at(j))v^=g[move_by(j,z)];
        if(v)return false;
    }
    return true;
}
inline int detect(const vector<Vec>&g,const Code&src){
    for(int z=src.n;z>=3;z--)if(src.n%z==0&&automorphism(g,src,z))return z;
    return 0;
}
struct Record {
    U x[4]{},tag=0;
    inline Record plus(const Record&v)const{
        Record y;
        for(int j=0;j<4;j++)y.x[j]=x[j]^v.x[j];
        y.tag=tag^v.tag;
        return y;
    }
    inline int weight()const{return pop(x[0])+pop(x[1])+pop(x[2])+pop(x[3]);}
    Bits word()const{
        Bits z;
        for(int j=0;j<4;j++)z.w[j]=x[j];
        return z;
    }
};
// If an unseen x has wt(x)<=W then all its translates are unseen.
// Each shifted intersection has at least q_i ones. The total unused
// allowance equals D=bW-z*sum(q_i). Count the odd excesses of intersections
// and append x_j with multiplicity b-load(j) for all underfilled blocks.
// This is an affine image of x, of weighted Hamming weight <= D.
// A simultaneous rotation of the image preserves its cost. Fix a one at
// coordinate zero in the first nonempty block, keeping every possible lift.
struct Image {
    int z=0,d=0,k=0,rk=0,gap=0,parity=-1;
    I patterns=0,count=0,accepted=0,checked=0;
    vector<int> cost;
    vector<Record> item,lifts;
    Record base;
    double predicted=none;
    I bound()const{
        // Count anchored patterns by a truncated generating polynomial.
        I total=parity!=1;
        for(int group=0;group<int(cost.size());group++){
            if(cost[group]>gap)continue;
            I a[21]{};a[cost[group]]=1;
            for(int j=group*z+1;j<d;j++){
                int c=cost[j/z];for(int t=gap;t>=c;t--)a[t]=min(inf,a[t]+a[t-c]);
            }
            for(int t=0;t<=gap;t++)if(parity<0||(t&1)==parity)total=min(inf,total+a[t]);
        }
        return total;
    }
    bool construct(const vector<Vec>&g,int K,const Frame&plan,int size,int W,bool even){
        z=size;k=K;int blocks=int(g.size())/z;
        vector<int> load(blocks);vector<Vec> p;vector<int> rhs;
        gap=plan.b*W;
        for(auto&u:plan.units){
            int q=u.credit;
            for(int j:u.reg.pos)load[j/z]++;
            if(u.reg.even&&(q&1))throw logic_error("uneven credit");
            gap-=z*q;
            if(u.reg.even)continue;
            cost.push_back(1);
            for(int s=0;s<z;s++){
                Vec a=0;
                for(int j:u.reg.pos)a^=g[move_by(j,z,s)];
                p.push_back(a);rhs.push_back(q&1);
            }
        }
        if(gap<0||gap>20)return false;
        parity=gap<plan.b||even||!(plan.b&1)?(gap&1):-1;
        for(int h=0;h<blocks;h++){
            if(load[h]>plan.b)throw logic_error("excess orbit load");
            if(load[h]==plan.b)continue;
            cost.push_back(plan.b-load[h]);
            for(int j=h*z;j<(h+1)*z;j++){p.push_back(g[j]);rhs.push_back(0);}
        }
        d=int(p.size());
        if(d>k+64||d<k-12)return false;
        Basis a;vector<int> dep,piv;
        for(int j=0;j<d;j++){
            if(a.insert(p[j]))piv.push_back(j);
            else dep.push_back(j);
        }
        rk=a.rank;
        if(k-rk>12||d-rk>64)return false;
        patterns=bound();
        if(patterns>=1000000000LL)return false;
        vector<Record> columns(k);
        item.resize(d);
        for(int h=0;h<d-rk;h++){
            U bit=U(1)<<h;item[dep[h]].tag=bit;
            Vec v=0;
            if(!a.express(p[dep[h]],v))throw logic_error("residual relation");
            while(v){columns[bitof(v)].tag|=bit;v&=v-1;}
        }
        for(Vec x:g)a.insert(x);
        if(a.rank!=k)throw logic_error("invalid code");
        for(int j=0;j<int(g.size());j++){
            Vec u=0;
            if(!a.express(g[j],u))throw logic_error("span");
            while(u){columns[bitof(u)].x[j>>6]|=U(1)<<(j&63);u&=u-1;}
        }
        for(int h=0;h<rk;h++)item[piv[h]]=columns[h];
        for(int h=0;h<d;h++)if(rhs[h])base=base.plus(item[h]);
        lifts.resize(1<<(k-rk));
        for(int i=1;i<int(lifts.size());i++)lifts[i]=lifts[i&(i-1)].plus(columns[rk+__builtin_ctz(i)]);
        predicted=12000.+(5.5+3.0*double(lifts.size())/ldexp(1.,d-rk))*patterns;
        return true;
    }
    template<class S> void traverse(S&s,int first,int paid,Record v){
        if(parity<0||(paid&1)==parity){
            if((count++&16383)==0)s.tick();
            if(!v.tag){
                accepted++;
                for(auto&lift:lifts){
                    if((checked++&65535)==0)s.tick();
                    Record w=v.plus(lift);
                    int wt=w.weight();
                    if(wt&&wt<s.best)s.announce(wt,w.word());
                }
            }
        }
        if(paid==gap)return;
        for(int j=first;j<d;j++){
            int next=paid+cost[j/z];
            if(next<=gap)traverse(s,j+1,next,v.plus(item[j]));
        }
    }
    template<class S>void run(S&s){
        traverse(s,d,0,base);
        for(int j=0;j<d;j+=z)if(cost[j/z]<=gap)
            traverse(s,j+1,cost[j/z],base.plus(item[j]));
        if(count!=patterns||checked!=accepted*I(lifts.size()))throw logic_error("image multiplicity");
    }
};
struct Plan{
    Frame root;
    Image image;
    int z=0,S=-1;
    double value=none;
    bool valid()const{return z>0&&!root.units.empty();}
    void header()const{
        cout<<"O "<<z<<" "<<S<<" "<<image.d<<" "<<image.rk<<" "<<image.parity<<" "<<image.patterns<<"\n";
    }
};
struct Wish {
    double price;
    int q,b,m,parity,gap; // gap is total surplus, negative for strict covers
};
inline Plan select(Planner&p,int z,bool allow_parity,bool allow_image,double cutoff,bool force_image=false){
    Plan ans;if(!z)return ans;
    int blocks=p.n/z;
    vector<Wish> menu;
    int low=max({p.k,p.n-128,3}),high=min({p.n,p.k+22,proj::MAXPOS});
    for(int m=low;m<=high;m++){
        int bound=(m+blocks-1)/blocks;
        for(int dual=0;dual<=int(allow_parity);dual++){
            if(dual&&(m<=p.k||((m&1)&&p.dual_even)))continue;
            for(int b=bound;b<=min(z,bound+2*dual);b++){
                int mean=b*p.W/z;
                for(int extra=0;extra<=int(allow_image);extra++){
                    int q=mean+1-extra;
                    if(dual)q+=q&1;
                    int gap=b*p.W-z*q;
                    if(q<=0||q>17+dual||q>m+1||(extra&&(gap<0||gap>20)))continue;
                    if(force_image&&!extra)continue;
                    if(extra){
                        int under=b*blocks-m;
                        if(z*(under+1-dual)<p.k-12)continue;
                    }
                    double cost=5000;
                    for(int t=0;t<q;t++)cost+=p.price.layer(m,t,0,dual).ns;
                    if(cost>=min(cutoff,none))continue;
                    menu.push_back({cost,q,b,m,dual,gap});
                }
            }
        }
    }
    sort(menu.begin(),menu.end(),[](auto&x,auto&y){return x.price<y.price;});
    mt19937_64 rnd=p.rng;
    int spent=0;set<int> collected;
    for(auto h:menu){
        if(h.price>=min(cutoff,ans.value)*1.01||spent>1500)break;
        int misses=0;
        for(int attempt=0;attempt<(h.parity?60:h.gap>=0?9:4);attempt++){
            if((++spent&31)==0)p.tick();
            vector<int> ids;ids.reserve(h.m);
            if(h.parity){
                if(!collected.count(h.m)){
                    collected.insert(h.m);
                    for(int j=0;j<6&&p.bank[h.m].size()<12;j++){
                        proj::Word u;if(!p.draw(h.m,u))break;
                    }
                }
                auto&bank=p.bank[h.m];
                if(attempt>=int(bank.size()))break;
                auto u=bank[attempt];
                for(int j=0;j<p.n;j++)if(proj::has(u,j))ids.push_back(j);
            }else{
                vector<int> sizes(blocks,h.b);
                for(int j=0;j<blocks*h.b-h.m;j++)sizes[j]--;
                shuffle(sizes.begin(),sizes.end(),rnd);
                for(int g=0;g<blocks;g++){
                    vector<int> u(z);iota(u.begin(),u.end(),g*z);shuffle(u.begin(),u.end(),rnd);
                    ids.insert(ids.end(),u.begin(),u.begin()+sizes[g]);
                }
            }
            vector<int> load(blocks);
            for(int j:ids)load[j/z]++;
            if(int(ids.size())!=h.m||*max_element(load.begin(),load.end())!=h.b)continue;
            shuffle(ids.begin(),ids.end(),rnd);
            Basis a;for(int j:ids)a.insert(p.mat.g[j]);
            if(p.k-a.rank>proj::MAXTAIL||h.m-a.rank>proj::MAXC)continue;
            Region v(p.mat.g,p.k,ids);
            if(h.parity&&!v.even)throw logic_error("non-dual check");
            int q=h.q+int(v.even&&(h.q&1)),gap=h.b*p.W-z*q;
            if(q>v.m+1||(force_image&&gap<0))continue;
            double actual=p.price.bill(v,q);
            if(actual>=min(cutoff,ans.value))continue;
            Plan out;out.z=z;out.S=gap;
            out.root.b=h.b;out.root.e=int(v.even);out.root.special=4;
            out.root.units.push_back({std::move(v),q});
            if(gap>=0){
                if(!allow_image||!out.image.construct(p.mat.g,p.k,out.root,z,p.W,p.code_even))continue;
                actual+=out.image.predicted;
            }
            if(actual>=min(cutoff,ans.value)){if(++misses>=3)break;continue;}
            out.value=actual;out.root.cost=actual;
            ans=std::move(out);
            if(actual<=h.price*1.001)break;
        }
    }
    return ans;
}
} // namespace orbit
