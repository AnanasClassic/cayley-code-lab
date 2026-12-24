// Input-only search on an arbitrary parity-check presentation.
// Connected components, low-degree checks and projection widths are derived from H.
#define LANES_LIBRARY
#include "lanes.cpp"
#include "reveal.hpp"
#include <map>
struct Settings{
    // u-dense-sparse-lambda-refresh-neg-order-steps-hints-split-mode
    int dense=1,sparse=2,lambda=50,refresh=0,neg=4,order=0,attempts=128,hints=0,structural=3,variant=0;
    explicit Settings(string name){
        replace(name.begin(),name.end(),'-',' ');
        istringstream opt(name);string m;
        opt>>m>>dense>>sparse>>lambda>>refresh>>neg>>order>>attempts>>hints>>structural>>variant;
        if(!opt||m!="u"||dense<0||dense>5||sparse<0||sparse>5||lambda<0||lambda>150||
           refresh<0||neg<0||neg>32||order<0||order>1||attempts<1||attempts>512||hints<0||hints>15||
           structural<0||structural>3||variant<0||variant>40)throw runtime_error("invalid unified parameters");
    }
};
struct Unified: Lanes{
    using Lanes::Lanes;
#include "network.inc"
    bool sparse=false,restore=false;
    int refresh=0,kind=1,usedbp=0,recognition=0;
    double mean_degree=0.;
    vector<vector<int>> blocks(){
        int parent[N];iota(parent,parent+n,0);
        auto root=[&](int i){while(i!=parent[i]){parent[i]=parent[parent[i]];i=parent[i];}return i;};
        // Each systematic generator is supported in one component. Their
        // spans have disjoint support and together generate the entire code.
        for(int i=0;i<k;i++)for(int j=0;j<r;j++)if(a[i].at(j))parent[root(f[i])]=root(p[j]);
        map<int,vector<int>> groups;
        for(int i=0;i<k;i++)groups[root(f[i])]={};
        for(int i=0;i<n;i++)if(groups.count(root(i)))groups[root(i)].push_back(i);
        vector<vector<int>> out;for(auto&r:groups)out.push_back(r.second);
        return out;
    }
    void restrict_to(const vector<int>&s,const vector<Bits>&data){
        h.clear();n=int(s.size());best=n+1;
        for(auto&row:data){
            Bits q;for(int j=0;j<n;j++)if(row.at(s[j]))q.flip(j);
            if(q.wt())h.push_back(q);
        }
        restart();
    }
    void classify(const Settings&opt,U seed){
        h.erase(remove_if(h.begin(),h.end(),[](auto&x){return x.wt()==0;}),h.end());
        bias=1;
        sparse=density();
        if((opt.structural&1)&&!sparse&&r>=64&&k>=40&&r<=512&&n>=180&&limit-elapsed()>.05){
            Reveal rec(h,n,seed^461927183u);
            double remain=limit-elapsed();
            restore=rec.run(now()+min(.28,.11*remain),1,96,16);
            recognition=rec.steps;
            if(restore){
                h=rec.found[rec.width].rows;sparse=density();
                if(check)validate_basis();
            }
        }
        for(const auto&v:h)mean_degree+=v.wt();
        mean_degree/=n;
    }
    void configure(const Settings&opt,U seed){
        kind=sparse?opt.sparse:opt.dense;
        bias=sparse?opt.lambda:0;biased=bias>0;
        refresh=sparse?opt.refresh:0;qual=opt.order;neg=min(n,opt.neg);cycles=10;
        bool low=mean_degree<=3.25;
        if(sparse){
            if(opt.hints&1){
                if(low){refresh=1;neg=4;qual=0;}
                else if(!(opt.hints&2))refresh=0;
            }
            if(opt.hints&4){
                if(low)refresh=max(refresh,1);
                else refresh=0;
            }
            if(opt.hints&8)bias=mean_degree>5.1?35:bias;
        }
        if(refresh&&any_of(h.begin(),h.end(),[](auto&u){return u.wt()<2;}))refresh=0;
        if(refresh)network();
        if(refresh==1)biased=false;
        steps=biased?opt.attempts:4;
        if(biased){
            beta=bias;center=45;tilt=0;potential=0;
            Temper::graph(seed);
        }
        restartEvery=2048;pref=focus=sparse?1:0;
        mode=1;split=50;
        int left=min(256,k/2);
        width=clamp(int(round(log2(max(1,bin(left))))),6,16);
        way=(kind==1||kind==4)?4:kind==5?0:3;
        softbits=kind==4?96:64;
        if(kind==0||kind==2||kind==5)tau=sparse?12:14;
        else tau=(kind==4?34:20)-(sparse?2:0);
        if(opt.variant==1)tau-=2;
        if(opt.variant==2)tau+=1;
        if(opt.variant==3){tau-=1;pref=focus=1;}
        if(opt.variant==4)mode=0;
        if(opt.variant>=8&&opt.variant<=32)tau=opt.variant;
        actual=min(softbits,r-width);
        if(actual<softbits&&(kind==1||kind==3||kind==4)){
            tau=clamp(int(round(actual*.5+(tau-.5*softbits)*sqrt(double(actual)/softbits))),1,48);
        }
        choose(way);memset(table,0,sizeof(table));
    }
    void impulse(){
        int t[N];
        bp(t);basis_from(t);
        if(check)validate_basis();
        perturbations();singles_pairs();
        if(refresh!=1){
            for(int i=1;i<k;i++){
                int j=windows()%(i+1);swap(a[i],a[j]);swap(f[i],f[j]);
            }
        }
        if(biased)update_counts();
        usedbp++;
    }
    template<int D>void iterate(){
        while(!timeup()&&bases<budget_bases&&best>1){
            if(refresh && bases%refresh==0){
                impulse();
                if(refresh==1)continue;
            }else advance_b<D>();
            if(check)validate_basis();
            switch(kind){
                case 0:sweep<3>();break;
                case 1:list<D,4,false>();break;
                case 2:kernel<D,3>();break;
                case 3:list<D,3,false>();break;
                case 4:
                    if(actual<=64)list<D,4,false>();
                    else list<D,4,true>();
                    break;
                case 5:kernel<D,0>();break;
            }
        }
    }
    void go(const Settings&opt,U seed){
        singles_pairs();
        if(r<64||k<8){
            while(!timeup()&&bases<budget_bases&&best>1){
                next(3);singles_pairs();
                if(k<=20&&bases>1)break;
            }
            return;
        }
        classify(opt,seed);
        if(best>1&&!timeup())configure(opt,seed);
        if(timeup()||best<=1)return;
        if(r<=128)iterate<2>();else if(r<=256)iterate<4>();else if(r<=512)iterate<8>();else iterate<16>();
    }
    void metrics(){
        cout<<"F u "<<sparse<<" "<<restore<<" "<<recognition<<" "<<mean_degree<<" "<<usedbp<<" "<<kind<<" "<<bias<<" "<<steps<<" "<<refresh<<" "<<tau<<" "<<width<<" "<<passed<<"\n";
    }
    void search(const string&file,const Settings&opt,U seed){
        auto parts=opt.structural&2?blocks():vector<vector<int>>{};
        if(parts.size()<=1){
            go(opt,seed);metrics();stats();return;
        }
        // Divide the common wall clock once and reassemble on the original H.
        double share=(limit-elapsed())/parts.size(),ends=elapsed();
        for(size_t j=0;j<parts.size()&&!timeup()&&best>1;j++){
            auto &s=parts[j];
            U u=seed+0x9e3779b97f4a7c15ULL*(j+1);
            auto v=make_unique<Unified>(file,u,start,(j+1==parts.size()?limit:ends+share*(j+1)));
            v->restrict_to(s,h);
            ostringstream buf;buf<<setprecision(12);
            auto old=cout.rdbuf(buf.rdbuf());
            try{v->go(opt,u);}catch(...){cout.rdbuf(old);throw;}
            cout.rdbuf(old);
            string line;istringstream input(buf.str());
            while(getline(input,line)){
                if(line.size()<3||line[0]!='W')continue;
                istringstream z(line);char key;double t;int w;
                z>>key>>t>>w;if(w>=best)continue;
                Bits x;
                for(int l=0;l<w;l++){int i;z>>i;x.flip(s.at(i-1));}
                verify(x,w);best=w;
                cout<<"W "<<t<<" "<<w;
                for(int t=0;t<n;t++)if(x.at(t))cout<<" "<<t+1;
                cout<<"\n";
            }
            v->metrics();bases+=v->bases;swaps+=v->swaps;checks+=v->checks;
            inserts+=v->inserts;queries+=v->queries;quick+=v->quick;
        }
        cout<<"F blocks "<<parts.size()<<"\n";
        stats();
    }
};
#ifndef UNIFIED_LIBRARY
int main(int argc,char**argv){
    try{
        if(argc<5)throw runtime_error("unified H parameters seed seconds [origin] [rounds]");
        double origin=argc>=6?stod(argv[5]):now();U seed=stoull(argv[3]);double limit=stod(argv[4]);
        if(!isfinite(limit)||limit<=0.)throw runtime_error("invalid limit");
        cout<<setprecision(12);
        unique_ptr<Unified>s(new Unified(argv[1],seed,origin,limit));
        if(argc>=7&&stoll(argv[6]))s->budget_bases=stoll(argv[6]);
        s->search(argv[1],Settings(argv[2]),seed);
    }catch(const exception&e){cerr<<e.what()<<endl;return 2;}
}
#endif
