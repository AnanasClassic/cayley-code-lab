    vector<int> histogram,want,group_list;
    vector<vector<int>> qr,qc;
    long long schedule_count=0,missed=0,overlap=0,obligatory=0,marks=0;
    double lambda=0.,ratio_quota=0.,mean_word=0.;
    vector<double> rates;
    vector<vector<long double>> completions;
    vector<int> types;
    mt19937_64 policy_rng;
    vector<int> uniform_composition(){
        // Uniform on feasible integer count vectors, to rounding of the PRNG draw.
        vector<int> picked(n+1);int left=k;
        for(int i=0;i<int(types.size());i++){
            int j=types[i],end=min(histogram[j],left);
            long double x=generate_canonical<long double,64>(policy_rng)*completions[i][left];
            int last=-1;
            for(int t=0;t<=end;t++){
                long double ways=completions[i+1][left-t];
                if(ways<=0)continue;
                last=t;
                if(x<ways)break;
                x-=ways;
            }
            if(last<0)throw logic_error("infeasible quota");
            picked[j]=last;left-=last;
        }
        if(left)throw logic_error("inconsistent quota");
        return picked;
    }
    void configure_alloc(){
        if(scheme<8)return;
        histogram.assign(n+1,0);
        for(int i=1;i<=classes;i++)histogram[mult[i]]++;
        allocation::Law law(histogram,k,scheme,intensity);
        lambda=law.lambda;ratio_quota=law.scale;mean_word=law.delta;
        want=law.q;types=law.active;
        mt19937_64 origin=setup_rng;
        setup_rng.seed(origin()^0x8097D1E251B7BEA9ULL);
        policy_rng.seed(origin()^0xE044A7BB34DA34C1ULL);
        if(scheme==15||scheme==18){
            int d=int(types.size());
            completions.assign(d+1,vector<long double>(k+1));
            completions[d][0]=1;
            for(int i=d-1;i>=0;i--)for(int s=0;s<=k;s++)
                for(int t=0;t<=min(s,histogram[types[i]]);t++)
                    completions[i][s]+=completions[i+1][s-t];
        }
        rates.resize(n+1);
        qr.resize(n+1);qc.resize(n+1);
        for(int j:law.active){
            rates[j]=law.leave[j]>0.?max(0.,-log(law.leave[j]/histogram[j])):100.;
            cout<<"F quota "<<j<<" "<<histogram[j]<<" "<<want[j]<<" "<<law.prob[j]<<" "<<law.leave[j]<<char(10);
        }
    }
    template<int D>void arrange_quota(){
        vector<int> order,fillers,rows(classes+1,-1),cols(classes+1,-1);
        for(int i=0;i<k;i++)rows[label[f[i]]]=i;
        for(int i=0;i<live;i++)cols[label[p[i]]]=i;
        for(int j=1;j<=classes;j++)
            for(int t=0;t<(scheme==10?mult[j]:1);t++)order.push_back(j);
        shuffle(order.begin(),order.end(),setup_rng);
        bool exact=false;
        vector<int> target=want;
        if(scheme==10){
            vector<int> mark(classes+1);int c=0;
            for(int j:order)if(!mark[j]++)order[c++]=j;
            order.resize(c);
        }else if(scheme==11){
            stable_sort(order.begin(),order.end(),[&](int i,int j){return mult[i]>mult[j];});
        }else if(scheme==16||scheme==17){
            vector<double> arrival(classes+1);
            for(int g:order){
                double r=scheme==16?rates[mult[g]]:pow(double(mult[g]),intensity*.01);
                arrival[g]=r>0.?exponential_distribution<double>(r)(policy_rng):numeric_limits<double>::infinity();
            }
            stable_sort(order.begin(),order.end(),[&](int i,int j){return arrival[i]<arrival[j];});
        }else if(scheme!=9){
            exact=true;
            if(scheme==15||(scheme==18&&policy_rng()%100<intensity*1ULL))target=uniform_composition();
            vector<int> take=target;int c=0;
            for(int g:order){
                if(take[mult[g]]>0){--take[mult[g]];order[c++]=g;}
                else fillers.push_back(g);
            }
            if(c!=k)throw logic_error("incomplete quota");
            order.resize(c);order.insert(order.end(),fillers.begin(),fillers.end());
        }
        // Greedily insert requested representatives. A dependent choice can
        // only be skipped when it is already in the span of earlier choices.
        if(int(order.size())!=classes)throw logic_error("incomplete order");
        int got=0,nat=0;
        vector<int> list(k);iota(list.begin(),list.end(),0);
        shuffle(list.begin(),list.end(),setup_rng);
        for(int z=0;z<classes&&got<k;z++){
            int g=order[z],i=rows[g];
            if(i<0){
                int j=cols[g];if(j<0)throw logic_error("missing class");
                for(int v:list)if(!fixedrow[v]&&a[v].at(j)){
                    int h=label[f[v]];pivot<D>(v,j);
                    cols[h]=j;rows[h]=-1;cols[g]=-1;rows[g]=v;i=v;break;
                }
            }
            if(i>=0){
                if(fixedrow[i])throw logic_error("repeated class");
                fixedrow[i]=true;++got;nat+=z<k;
            }
        }
        if(got!=k)throw logic_error("missing basis");
        ++schedule_count;missed+=nat<k;overlap+=nat;
        fill(fixedrow,fixedrow+k,false);
        for(auto&v:qr)v.clear();
        for(auto&v:qc)v.clear();
        for(int i=0;i<k;i++){
            int c=mult[label[f[i]]];qr[c].push_back(i);marks+=c>1;
        }
        for(int j=0;j<live;j++)qc[mult[label[p[j]]]].push_back(j);
        group_list.clear();
        for(int j=1;j<=n;j++){
            if(nat==k&&exact&&int(qr[j].size())!=target[j])throw logic_error("wrong quota");
            int m=min(qr[j].size(),qc[j].size());
            while(m-->0)group_list.push_back(j);
        }
        // A singleton sweep starts every round, also after rank repair.
        singles_pairs(false);
        obligatory+=k;
    }
    template<int D>inline void move_alloc(){
        if(group_list.empty()){
            // Some allocations forbid all composition-preserving exchanges.
            // Only independent full-support restarts give a fixed-code guarantee.
            return;
        }
        for(int t=0;t<steps;t++)for(int s=0;s<32;s++){
            int c=group_list[moves()%group_list.size()];
            int i=qr[c][moves()%qr[c].size()],j=qc[c][moves()%qc[c].size()];
            proposed++;
            if(!a[i].at(j))continue;
            if(check&&(mult[label[f[i]]]!=c||mult[label[p[j]]]!=c))throw logic_error("drift");
            pivot<D>(i,j);changes++;break;
        }
    }
