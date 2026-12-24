#pragma once
// Saturated cover. On the boundary sum_i q_i = bW, an unseen word of weight
// at most W has weight exactly W, lives on columns of load b and realizes
// every projected weight exactly. Restrict message coefficients to the
// linear span of the remaining affine parity constraints, then re-cover.
namespace edge {
using namespace ac;
using proj::Frame;
using proj::Planner;
using proj::Price;
using proj::Spec;
using proj::none;
struct Contract {
    bool chosen=false,closed=false;
    int k=0,pinned=0,extra=0;
    vector<int> keep,drop;
    Frame leaf;
    unique_ptr<Price> small;
    void print(int W)const{
        cout<<"X "<<W<<" "<<k<<" "<<pinned<<" "<<extra<<" "<<closed<<" "<<drop.size();
        for(int j:drop)cout<<" "<<j+1;
        cout<<"\n";
    }
};
// Produce the systematic representation of a shortened, restricted code.
// The copy is used only for the dual-word sampler, never for verification.
inline unique_ptr<Code> as_code(const Code&source,const vector<Vec>&cols,int k){
    auto z=make_unique<Code>(source);z->n=int(cols.size());z->r=z->n-k;z->k=k;
    Basis e;int t=0;
    for(int j=0;j<z->n;j++){
        int prev=e.rank;
        if(e.insert(cols[j]))z->f[prev]=j;
        else z->p[t++]=j;
    }
    if(e.rank!=k||t!=z->r)throw logic_error("quotient failure");
    for(int i=0;i<k;i++)z->a[i]=Bits{};
    for(int j=0;j<t;j++){
        Vec v=0;
        if(!e.express(cols[z->p[j]],v))throw logic_error("systematic expression");
        while(v){z->a[bitof(v)].flip(j);v&=v-1;}
    }
    return z;
}
inline bool finish(Planner&root,Frame&first,Contract&dest,const string&mode,
                   const Code&src,U seed,double maxcost){
    int n=root.n,k=root.k,b=first.b,W=root.W;
    vector<int> load(n);
    auto&g=root.mat.g;
    int demand=0;
    for(auto&u:first.units){
        demand+=u.credit;
        for(int j:u.reg.pos)if(++load.at(j)>b)throw logic_error("edge overfull");
    }
    if(demand!=b*W)return false;
    Basis eq;Contract out;out.chosen=true;
    for(int j=0;j<n;j++){
        if(load[j]<b&&mode!="eqonly"){eq.insert(g[j]);out.drop.push_back(j);}
        else out.keep.push_back(j);
    }
    out.pinned=eq.rank;
    bool have=false;Vec anchor=0;
    auto impose=[&](Vec row,int rhs){
        if(!rhs)eq.insert(row);
        else if(!have){anchor=row;have=true;}
        else eq.insert(row^anchor);
    };
    if(mode!="eqzero"){
        for(auto&u:first.units){
            Vec x=0;for(int j:u.reg.pos)x^=g[j];
            impose(x,u.credit&1);
        }
        Vec sum=0;for(auto x:g)sum^=x;
        impose(sum,W&1);
    }
    out.extra=eq.rank-out.pinned;
    out.k=k-eq.rank;
    Vec z=0;
    if(!out.k||(have&&eq.express(anchor,z))){
        out.closed=true;
        dest=move(out);return true;
    }
    if(!eq.rank)return false;
    int r=eq.rank;
    for(int j:out.keep)eq.insert(g[j]);
    if(eq.rank!=k)throw logic_error("quotient basis");
    vector<Vec> cols;Vec sum=0;
    int m=int(out.keep.size());
    for(int j:out.keep){
        Vec v=0;
        if(!eq.express(g[j],v))throw logic_error("quotient column");
        cols.push_back(v>>r);sum^=cols.back();
    }
    if((W&1)&&!sum){
        out.closed=true;
        dest=move(out);return true;
    }
    if(m-out.k>149||m<=out.k||out.k<2)return false;
    Packing small(cols,out.k);
    auto src2=as_code(src,cols,out.k);
    out.small=make_unique<Price>(m,out.k,root.price.style);
    auto sub=make_unique<Planner>(small,*out.small,*src2,seed^0x24a9b667ULL,W,root.B,!sum,root.tick);
    out.leaf=sub->obtain(true,false);
    if(out.leaf.units.empty()||first.cost+out.leaf.cost>=maxcost)return false;
    if(out.leaf.b<=0)throw logic_error("empty subcover");
    out.leaf.check(m,W);
    for(auto&u:out.leaf.units){
        for(int&j:u.reg.pos)j=out.keep.at(j);
        for(int&j:u.reg.out)j=out.keep.at(j);
    }
    dest=move(out);return true;
}
struct Option{Spec spec;double estimated;};
inline void choose(Planner&root,Frame&best,Contract&answer,const string&mode,const Code&src,U seed){
    if(root.W<=2||root.lo>root.hi||root.n-root.k>149)return;
    root.edge=true;
    vector<Option> menu;
    double cutoff=best.cost;
    if(mode=="eqforce")cutoff=none;
    double ref=best.units.empty()?1.e12:best.cost;
    set<vector<int>> seen;
    for(int gap:{0,4,8,12,16,20,26,34}){
        if(gap>0&&(mode=="eqshallow"||mode=="eqonly"))break;
        root.spare=gap;root.options.clear();
        root.profiles(true);
        for(auto&s:root.options){
            if(s.cost>=cutoff)continue;
            int delta=s.b*root.n;
            vector<int> key={s.b,s.e,s.special};
            for(auto w:s.wants){delta-=w.m;key.push_back((w.m*20+w.q)*2+w.even);}
            if(!seen.insert(key).second)continue;
            if(s.special==1)delta/=2;
            if(mode=="eqonly")delta=0;
            delta=max(0,min(root.k-1,delta));
            int more=mode=="eqzero"?0:max(0,s.a-s.e-1);
            if(!delta&&!more&&mode=="eqzero")continue;
            double price=s.cost+ref*exp(-.17*delta-.32*more);
            menu.push_back({move(s),price});
        }
    }
    sort(menu.begin(),menu.end(),[](auto&a,auto&b){return a.estimated<b.estimated;});
    int built=0,attempts=0;
    for(auto&p:menu){
        if(attempts>=32||built>=5)break;
        auto&s=p.spec;
        if(s.cost>=cutoff||(mode!="eqforce"&&p.estimated>=1.04*cutoff))continue;
        Frame first;first.cost=cutoff;
        bool ok=false;
        for(int i=0;i<2;i++){
            attempts++;
            if(root.install(s,first)){ok=true;break;}
        }
        if(!ok)continue;
        root.tick();built++;
        Contract cur;
        if(!finish(root,first,cur,mode,src,seed,cutoff))continue;
        first.cost+=cur.closed?0.:cur.leaf.cost;
        if(first.cost>=cutoff)continue;
        cutoff=first.cost;
        best=move(first);answer=move(cur);
        if(mode=="eqforce")break;
    }
}
} // namespace edge
