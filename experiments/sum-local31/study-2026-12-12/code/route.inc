// A policy acts only on the supplied binary check matrix. No target, family
// label or training-set index is available to it.
struct Recipe{
    int flags=31,depth=20,small=10,need=70;
    string dense,walk,local;
    explicit Recipe(string arg){
        replace(arg.begin(),arg.end(),'/',' ');
        istringstream in(arg);string q,extra;
        if(!(in>>q>>flags>>depth>>small>>need>>dense>>walk>>local)||(in>>extra)||q!="q"||
            flags<0||flags>=256||depth<0||depth>200||small<2||small>16||need<0||need>100)
            throw runtime_error("invalid policy");
    }
};
struct Combined:Unified{
    using Unified::Unified;
    // 1 split direct sums, 2 seek a full regular presentation, 4 recover
    // short checks, 8 use reliability ordering at low degree, 16 admit
    // a partial row space as a guide, 32 use an independent guide,
    // 64 use only checks of weight at most the median plus two,
    // 128 ignore a sparse presentation (negative control).
    static bool begins(const string& z,const char *prefix){return z.rfind(prefix,0)==0;}
    template<class P>unique_ptr<P> project()const{
        auto q=make_unique<P>(static_cast<const Code&>(*this),nullptr);
        q->budget_bases=budget_bases;
        return q;
    }
    void tiny(){
        for(int i=1;i<(1<<k)&&best>1;i++){
            // Reconstruct from Gray coefficients. The check part lives in
            // packed order, so only use the generator-coordinate selector.
            int y=i^(i>>1),d=pop(unsigned(y));Bits q;
            int idx[24],cnt=0;
            while(y){int j=__builtin_ctz(y);idx[cnt++]=j;q.add(a[j]);y&=y-1;}
            ++checks;
            if(d+q.wt()<best)output(q,d,idx,d+q.wt());
            if(!(i&511)&&timeup())break;
        }
        ++bases;stats();
    }
    void plain(U seed){
        if(k<=20){tiny();return;}
        if(r<64){singles_pairs();while(!timeup()&&best>1&&bases<budget_bases){next(4);singles_pairs();}stats();return;}
        go(Settings("u-1-5-50-0-4-0-128-1-0-0"),seed);stats();
    }
    void process(const Recipe& plan,U seed){
        string strategy="fallback";int nchecks=0,localrank=0,covered=0,passes=0;
        double degree=0.;int via=0;
        auto tag=[&](){
            cout<<"F route "<<strategy<<" "<<n<<" "<<k<<" "<<r<<" "<<sparse<<" "<<restore<<" "<<recognition
                <<" "<<passes<<" "<<nchecks<<" "<<localrank<<" "<<covered<<" "<<degree<<" "<<via<<" "<<elapsed()<<char(10);
        };
        if(k<=20||r<80||timeup()){tag();plain(seed);return;}
        h.erase(remove_if(h.begin(),h.end(),[](auto&v){return !v.wt();}),h.end());
        bias=1;
        if(!(plan.flags&128)){
            sparse=density();
            if(!sparse&&(plan.flags&2)){
                Settings opt("u-1-5-50-0-4-0-128-1-1-0");
                classify(opt,seed);
            }
        }
        vector<Bits> guide;
        Relations rel;
        if(sparse){
            via=restore?2:1;
            for(auto&v:h)degree+=v.wt();
            degree/=n;
        }else if((plan.flags&4)&&plan.depth&&r<=768){
            rel.discover(h,n,r,plan.small,plan.depth,seed^518218761ULL);
            passes=rel.passes;nchecks=rel.detected.size();localrank=rel.row.size();
            if(localrank){
                Bits union0;
                for(auto&x:rel.row)for(int j=0;j<(n+63)/64;j++)union0.w[j]|=x.w[j];
                covered=union0.wt();
            }
            if(localrank*100>=plan.need*r&&covered*100>=85*n&&((plan.flags&16)||localrank==r)){
                int degree_sum=0,deg[N]{},cutoff=plan.small;
                const auto&v=(plan.flags&32)?rel.row:rel.detected;
                if((plan.flags&64)&&!v.empty())cutoff=min(cutoff,v[v.size()/2].wt()+2);
                for(auto&x:v){
                    int w=x.wt();if(w<2||w>cutoff)continue;
                    bool allowed=true;
                    for(int i=0;i<n;i++)if(x.at(i)&&deg[i]>=32){allowed=false;break;}
                    if(!allowed)continue;
                    guide.push_back(x);degree_sum+=w;
                    for(int i=0;i<n;i++)deg[i]+=x.at(i);
                    if(guide.size()==2048)break;
                }
                degree=double(degree_sum)/n;
                if(degree>=1.55&&degree<=16.0){
                    RowSpan fresh(n);int fullrank=0;
                    for(auto&x:guide)fullrank+=fresh.insert(x);
                    if(fullrank>r)throw logic_error("inconsistent row space");
                    if(fullrank==r||((plan.flags&16)&&100*fullrank>=plan.need*r)){
                        sparse=true;via=(fullrank==r?3:4);
                        if(check){
                            auto aug=h;aug.insert(aug.end(),guide.begin(),guide.end());
                            if(Reveal::eliminate(aug,n,nullptr)!=r)throw logic_error("bad short checks");
                        }
                    }
                }
                if(!sparse)guide.clear();
            }
        }
        if(timeup()){tag();singles_pairs();stats();return;}
        if(sparse&&plan.walk!="none"){
            const auto& checks0=guide.empty()?h:guide;
            bool impulse=(plan.flags&8)&&degree<=3.25&&
                none_of(checks0.begin(),checks0.end(),[](auto&row){return row.wt()<2;});
            if(impulse||begins(plan.walk,"i-")){
                strategy=impulse?"i-4-10-0-0":plan.walk;tag();
                auto q=project<Impulse>();q->execute(strategy,move(guide));return;
            }
            strategy=plan.walk;tag();
            auto q=project<EqualWalk>();q->budget_bases=budget_bases==numeric_limits<long long>::max()?0:budget_bases;
            q->wall_target=q->budget_bases?0.:limit;
            q->runenergy(strategy,seed,move(guide));return;
        }
        if(k<=512&&r<=512){
            if(!sparse&&localrank&&plan.local!="none"&&plan.local!="skip"){
                strategy=plan.local;
                if(begins(strategy,"c-")||begins(strategy,"pc-")){
                    if(k<=350){
                        tag();auto q=project<Catalog>();q->rel=move(rel);
                        opposite::Protect hedge;hedge.view=1;hedge.mode=3;
                        bool use=strategy.front()=='p';
                        q->run_c(strategy.substr(use?1:0),seed,use?&hedge:nullptr);return;
                    }
                    strategy="e-1-3-64-4-256-16-t-1-10-20-100-50-3-0-5-5-19-1-1-100-50-4";
                }
                tag();auto q=project<Locks>();q->rel=move(rel);
                q->execute_l(strategy,seed);return;
            }
            strategy=plan.dense;
            if(begins(strategy,"b-")){tag();project<Blend>()->start_search(strategy);return;}
            if(begins(strategy,"j-")){tag();project<Tiles>()->run_t(strategy);return;}
            if(begins(strategy,"y-")){tag();project<Mirror>()->run_m(strategy);return;}
            if(strategy!="plain")throw logic_error("dense rule");
        }
        if(begins(plan.dense,"b-")||begins(plan.dense,"j-")||begins(plan.dense,"y-")){
            strategy=begins(plan.dense,"b-")?plan.dense:"b-3-0-5-5-19-1-1-100-50-4";
            tag();project<Blend>()->start_search(strategy);return;
        }
        strategy="fallback";tag();plain(seed);
    }
    void run(const Recipe& plan,U seed){
        auto parts=(plan.flags&1)?blocks():vector<vector<int>>{};
        if(parts.size()<=1){process(plan,seed);return;}
        const double first=elapsed(),slice=(limit-first)/parts.size();
        // Direct products have distance equal to the smallest component distance.
        // Verify each strict improvement against the original check matrix.
        for(size_t j=0;j<parts.size()&&!timeup()&&best>1;j++){
            auto&part=parts[j];
            U child_seed=seed+0x9e3779b97f4a7c15ULL*(j+1);
            auto v=project<Combined>();v->limit=(j+1==parts.size()?limit:first+slice*(j+1));
            v->moves.seed(child_seed);v->windows.seed(0x5168d91276ULL^child_seed);
            v->restrict_to(part,h);
            ostringstream buf;buf<<setprecision(12);
            auto old=cout.rdbuf(buf.rdbuf());
            try{v->process(plan,child_seed);}catch(...){cout.rdbuf(old);throw;}
            cout.rdbuf(old);
            string line;istringstream input(buf.str());
            while(getline(input,line)){
                if(line.rfind("F route ",0)==0){cout<<line<<char(10);continue;}
                if(line.rfind("S ",0)==0){
                    istringstream s(line);char key;long long a1,a2,a3,a4,a5,a6,a7;
                    if(!(s>>key>>a1>>a2>>a3>>a4>>a5>>a6>>a7))throw logic_error("missing work");
                    bases+=a1;swaps+=a2;checks+=a3;inserts+=a4;queries+=a5;quick+=a6;seen+=a7;continue;
                }
                if(line.size()<3||line[0]!='W')continue;
                istringstream z(line);char key;double t;int w;
                z>>key>>t>>w;if(w>=best)continue;
                Bits x;
                for(int l=0;l<w;l++){int i;z>>i;x.flip(part.at(i-1));}
                verify(x,w);best=w;
                cout<<"W "<<t<<" "<<w;
                for(int t=0;t<n;t++)if(x.at(t))cout<<" "<<t+1;
                cout<<"\n";
            }
        }
        cout<<"F parts "<<parts.size()<<char(10);stats();
    }
};
int main(int argc,char**argv){
    try{
        if(argc<5)throw runtime_error("suite H policy seed seconds [origin] [rounds]");
        double origin=argc>=6&&stod(argv[5])!=0?stod(argv[5]):now();U seed=stoull(argv[3]);double limit=stod(argv[4]);
        if(!isfinite(limit)||limit<=0.)throw runtime_error("invalid time");
        cout<<setprecision(12);
        string arg=argv[2];
        auto s=make_unique<Combined>(argv[1],seed,origin,limit);
        if(argc>=7&&stoll(argv[6])>0)s->budget_bases=stoll(argv[6]);
        if(arg.rfind("u-",0)==0)s->search(argv[1],Settings(arg),seed);
        else s->run(Recipe(arg),seed);
    }catch(const exception&e){cerr<<e.what()<<endl;return 2;}return 0;
}
