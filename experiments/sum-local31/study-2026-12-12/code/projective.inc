    LocalStructure geo;
    int locmode=0,walkmode=0,active0=0;
    vector<LocalStructure::Slot> buckets;
    vector<int> localwant,whole_groups,bit_groups;
    long long chunk_requested=0,chunk_ok=0,mixed_initial=0,whole_initial=0,marks_total=0,blocksum=0;
    double opt_tau=0.,gtarget=0.,gcost=0.;
    void configure_projective(){
        locmode=scheme%10;walkmode=scheme/10-2;
        if(locmode>8||walkmode<0||walkmode>4)throw logic_error("block policy");
        vector<LocalStructure::col> gen(classes+1);
        for(int i=0;i<k;i++){
            gen[label[f[i]]][i>>6]|=1ULL<<(i&63);
            for(int j=0;j<r;j++)if(a[i].at(j))gen[label[p[j]]][i>>6]|=1ULL<<(i&63);
        }
        geo.construct(gen,mult);
        if(geo.dims<k||geo.dims>classes)throw logic_error("group rank");
        active0=geo.dims-k;
        rwidth=active0>=64+width?active0:r;
        int l=geo.kinds.size();
        buckets.resize(l);localwant.assign(l,0);
        mt19937_64 origin=setup_rng;
        setup_rng.seed(origin()^0x8097D1E251B7BEA9ULL);
        policy_rng.seed(origin()^0xE044A7BB34DA34C1ULL);
        vector<double> bits(l,0);
        if(geo.dims>k){
            budgetlaw::Curve law(geo.kinds,k);
            opt_tau=law.E;
            // All program quantities here are totals in bits, not per block.
            auto z=locmode==5?law.solve(.25*intensity):locmode==4?law.first:law.exact;
            gcost=z.D;gtarget=z.rate;
            if(locmode==6){
                double prop=intensity/100.;
                for(int j=0;j<l;j++)z.b[j]=(1.-prop)*law.first.b[j]+prop*law.exact.b[j];
            }
            for(int j=0;j<l;j++){
                auto&t=geo.kinds[j];
                if(locmode==7)z.b[j]=t.a*(1.-double(k)/geo.dims);
                bits[j]=min(t.a,max(0.,t.a-z.b[j]))*t.p;
            }
        }else for(int j=0;j<l;j++)bits[j]=geo.kinds[j].a*geo.kinds[j].p;
        // Round to whole groups, with at most one partially requested group.
        vector<int> C;int rest=k;
        for(int j=0;j<l;j++){
            auto&t=geo.kinds[j];buckets[j].p=t.p;
            localwant[j]=int(floor(bits[j]/t.p+1.e-9))*t.p;
            rest-=localwant[j];
            if(localwant[j]<t.a*t.p)C.push_back(j);
        }
        stable_sort(C.begin(),C.end(),[&](int i,int j){
            return (bits[i]-localwant[i])/buckets[i].p>(bits[j]-localwant[j])/buckets[j].p;
        });
        for(int j:C)if(rest){
            int add=min(rest,buckets[j].p);localwant[j]+=add;rest-=add;
        }
        if(rest||*min_element(localwant.begin(),localwant.end())<0)throw logic_error("allocation rounding");
        for(int j=0;j<l;j++){
            auto&t=geo.kinds[j];cout<<"F inner "<<t.p<<" "<<t.c<<" "<<geo.per[j].size()<<" "<<localwant[j]<<" "<<bits[j]<<char(10);
        }
    }
    void install_active(int q,int j){
        if(q==j)return;
        for(int i=0;i<k;i++)if(a[i].at(q)!=a[i].at(j)){a[i].flip(q);a[i].flip(j);}
        swap(p[q],p[j]);
    }
    template<int D>void arrange_blocks(){
        using Slot=LocalStructure::ids;
        vector<int> points;int N0=geo.parts.size();
        bool physical=locmode==0;
        for(int x=1;x<=classes;x++)for(int t=0;t<(physical?mult[x]:1);t++)points.push_back(x);
        shuffle(points.begin(),points.end(),setup_rng);
        if(locmode==8)stable_sort(points.begin(),points.end(),[&](int i,int j){return mult[i]>mult[j];});
        vector<LocalStructure::Basis> base(N0);
        vector<int> direct;
        for(int x:points)if(base[geo.component[x]].insert(geo.mask[x],x))direct.push_back(x);
        if(int(direct.size())!=geo.dims)throw logic_error("basis extraction");
        vector<int> request,backup;
        if(locmode==0||locmode==1||locmode==8)request=direct;
        else{
            vector<int> order(N0);iota(order.begin(),order.end(),0);
            shuffle(order.begin(),order.end(),policy_rng);
            vector<int> take=localwant;
            for(int v:order){
                auto&u=geo.parts[v];
                for(int j=0;j<u.p;j++){
                    int x=base[v].positions[j];
                    if(locmode==2)request.push_back(x);
                    else if(take[u.type]){request.push_back(x);--take[u.type];}
                    else backup.push_back(x);
                }
            }
            if(locmode!=2){
                if(int(request.size())!=k)throw logic_error("initial count mismatch");
                shuffle(request.begin(),request.end(),policy_rng);
                shuffle(backup.begin(),backup.end(),policy_rng);
                request.insert(request.end(),backup.begin(),backup.end());
            }
        }
        vector<int> rows(classes+1,-1),cols(classes+1,-1),priority(k);
        for(int i=0;i<k;i++)rows[label[f[i]]]=i;
        for(int j=0;j<live;j++)cols[label[p[j]]]=j;
        iota(priority.begin(),priority.end(),0);
        shuffle(priority.begin(),priority.end(),setup_rng);
        int got=0,nat=0;
        for(int q=0;q<geo.dims&&got<k;q++){
            int g=request[q],i=rows[g];
            if(i<0){
                int j=cols[g];if(j<0)throw logic_error("absent representative");
                for(int v:priority)if(!fixedrow[v]&&a[v].at(j)){
                    int h=label[f[v]];
                    pivot<D>(v,j);
                    cols[h]=j;rows[h]=-1;cols[g]=-1;rows[g]=v;i=v;break;
                }
            }
            if(i>=0){
                if(fixedrow[i])throw logic_error("double request");
                fixedrow[i]=true;++got;nat+=q<k;
            }
        }
        if(got!=k)throw logic_error("rank repair");
        ++schedule_count;missed+=nat<k;overlap+=nat;
        fill(fixedrow,fixedrow+k,false);
        shuffle(direct.begin(),direct.end(),setup_rng);
        int off=0;
        for(int x:direct)if(cols[x]>=0){
            int q=cols[x];int h=label[p[off]];
            install_active(q,off);cols[h]=q;cols[x]=off;off++;
        }
        if(off!=active0)throw logic_error("active directions");
        for(auto&w:buckets)w.clear();
        vector<int> cnt(N0);
        for(int i=0;i<k;i++){
            int x=label[f[i]],u=geo.component[x];
            ++cnt[u];marks+=mult[x]>1;marks_total+=geo.parts[u].p>1;
            buckets[geo.parts[u].type].rows.push_back(i);
        }
        for(int j=0;j<active0;j++)buckets[geo.type(label[p[j]])].cols.push_back(j);
        for(int h=0;h<N0;h++){
            int d=geo.parts[h].p,t=geo.parts[h].type;
            if(cnt[h]!=0&&cnt[h]!=d){mixed_initial++;continue;}
            Slot S{};
            if(cnt[h]){
                for(int u=0;u<d;u++)S[u]=rows[base[h].positions[u]];
                buckets[t].from.push_back(S);whole_initial++;
            }else{
                for(int u=0;u<d;u++)S[u]=cols[base[h].positions[u]];
                buckets[t].to.push_back(S);
            }
            if(check)for(int u=0;u<d;u++)if(S[u]<0||S[u]>=(cnt[h]?k:active0))throw logic_error("bad local slot");
        }
        whole_groups.clear();bit_groups.clear();
        for(int t=0;t<int(buckets.size());t++){
            auto &w=buckets[t];
            if(nat==k&&locmode>=3&&locmode<=7&&localwant[t]!=int(w.rows.size()))throw logic_error("wrong block count");
            int cap=min(w.from.size(),w.to.size())*w.p;
            for(int j=0;j<cap;j++)whole_groups.push_back(t);
            cap=min(w.rows.size(),w.cols.size());
            for(int j=0;j<cap;j++)bit_groups.push_back(t);
        }
        singles_pairs(false);obligatory+=k;
        if(check)validate_basis();
    }
    template<int D>inline void move_blocks(){
        if(!active0)return;
        int mode=walkmode;
        if(mode==3)mode=whole_groups.empty()?1:2;
        if(mode==4)mode=whole_groups.empty()?0:2;
        if((mode==2&&whole_groups.empty())||(mode==1&&bit_groups.empty()))return;
        for(int t=0;t<steps;){
            int cost=1;
            for(int tries=0;tries<32;tries++){
                proposed++;
                if(mode==2){
                    auto &o=buckets[whole_groups[moves()%whole_groups.size()]];
                    auto rows=o.from[moves()%o.from.size()];auto cols=o.to[moves()%o.to.size()];
                    int p0=o.p;chunk_requested++;
                    if(!LocalStructure::elimination<D>(a,rows,cols,p0))continue;
                    for(int i=0;i<p0;i++)pivot<D>(rows[i],cols[i]);
                    if(check)for(int i=0;i<p0;i++){
                        if(geo.component[label[f[rows[i]]]]!=geo.component[label[f[rows[0]]]]||
                           geo.component[label[p[cols[i]]]]!=geo.component[label[p[cols[0]]]])throw logic_error("broken exchange");
                    }
                    cost=p0;chunk_ok++;changes+=p0;break;
                }
                int i,j;
                if(mode){
                    auto &o=buckets[bit_groups[moves()%bit_groups.size()]];
                    i=o.rows[moves()%o.rows.size()];j=o.cols[moves()%o.cols.size()];
                    if(check&&geo.type(label[f[i]])!=geo.type(label[p[j]]))throw logic_error("type drift");
                }else{i=moves()%k;j=moves()%active0;}
                if(!a[i].at(j))continue;
                pivot<D>(i,j);changes++;break;
            }
            t+=cost;
        }
    }
