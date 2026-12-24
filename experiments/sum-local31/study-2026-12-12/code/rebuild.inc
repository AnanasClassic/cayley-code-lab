    double expiry=1e90;
    int projection_passes=0,done=0,pre_rank=0,pre_count=0,final_rank=0;
    long long projected=0,hits0=0,examined0=0;
    void collect(const vector<Bits>&h,int n,int r,int maxDegree,int count,U seed){
        // Bounded discovery heuristic. A deadline or incomplete enumeration
        // is allowed here. No confidence statement is based on this route.
        int cfg=high-32,group=cfg/8,rule=cfg%8;
        int radius[]={2,3,3,4,4,4,4,4};
        int plus[]={7,14,19,17,20,23,26,30};
        if(group>5)throw logic_error("unsupported discovery policy");
        int pilot=group?min(count,(group>=3?12:4)):0;
        coverage::Filtration saved(n);
        if(pilot){
            int old=high;high=(group==2||group==4)?3:0;
            discover(h,n,r,maxDegree,pilot,seed);
            high=old;
            for(auto&v:row)saved.put(v,v.wt());
        }else for(auto&v:h){
            int w=v.wt();if(w&&w<=maxDegree)saved.put(v,w);
        }
        pre_rank=saved.count;pre_count=detected.size();final_rank=saved.count;
        if(pilot&&(saved.count==r||pre_count>2*r||(group==5&&saved.count==0)))return;
        auto basis=h;
        if(int(basis.size())!=r&&Reveal::eliminate(basis,n,nullptr)!=r)throw logic_error("row space changed");
        coverage::Uniform scan(n,r);
        mt19937_64 rnd(seed^81911357219ULL);
        int m=min(n,r+plus[rule]);
        auto put=[&](const Bits&x,int wt){saved.put(x,wt);};
        for(int it=pilot;it<count&&now()<expiry&&saved.count<r;it++){
            vector<int> p(n);iota(p.begin(),p.end(),0);
            for(int j=0;j<m;j++)swap(p[j],p[uniform_int_distribution<int>(j,n-1)(rnd)]);
            p.resize(m);
            auto info=scan.scan(basis,p,radius[rule],maxDegree,put,expiry,250000,18);
            projected+=info.joined;hits0+=info.hits;examined0+=info.examined;
            done+=info.complete;++projection_passes;++passes;
            if((projection_passes>=4&&!saved.count)||saved.dim(4)>=max(5,r/20))break;
        }
        row=saved.ordered();detected=row;seen=detected.size();final_rank=seen;
    }
