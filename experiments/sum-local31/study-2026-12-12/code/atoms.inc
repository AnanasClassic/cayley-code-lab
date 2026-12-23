    // A table record can use a direction in a complete information
    // block instead of an individual row. The total number of records,
    // hash widths, and group walk remain unchanged. Slots move only by
    // exchanging two complete blocks with the same weight enumerator.
    struct AtomSet{
        LocalStructure::ids rows{};
        int dim=0;
        vector<int> targets;
    };
    struct Atom{
        uint16_t pos[5]{};
        int count=0;
        array<U,8> selector{};
        void clear(){count=0;selector.fill(0);}
        void append(int i){
            if(count>=5)throw logic_error("unsupported direction");
            pos[count++]=i;selector[i>>6]^=U(1)<<(i&63);
        }
    };
    vector<vector<int>> dir;
    vector<AtomSet> collection;
    array<Atom,513> atoms{};
    int group_of[N]{};
    int record=0,scan_order=0;
    mt19937_64 atomrng;
    alignas(64) Bits expanded[513];
    long long atomic=0,discard=0,dircount=0,dirsum=0,dircost=0,arity[21]{};
    void init_atoms(){
        if(!record)return;
        if(record<1||record>5||signal<2)throw logic_error("direction method");
        atomrng=windows;atomrng.discard(1847);
        dir.resize(geo.parts.size());
        for(int i=0;i<int(dir.size());i++){
            auto &u=geo.parts[i];
            auto &q=dir[i];
            for(int j=1;j<1<<u.p;j++)q.push_back(j);
            shuffle(q.begin(),q.end(),atomrng);
            if(record!=5&&record!=1)stable_sort(q.begin(),q.end(),[&](int x,int y){return u.weights[x-1]<u.weights[y-1];});
            if(record==2){
                vector<int> good;LocalStructure::Basis b;
                for(int x:q)if(b.insert(x,x))good.push_back(x);
                if(int(good.size())!=u.p)throw logic_error("local directions incomplete");
                q.swap(good);
            }
        }
        expanded[k]=Bits{};atoms[k].clear();
    }
    void refresh(int group){
        auto &S=collection[group];
        int u=geo.component[label[f[S.rows[0]]]];
        auto &v=geo.parts[u];
        if(check){
            if(S.dim!=v.p||S.targets.size()>dir[u].size())throw logic_error("bad record count");
            for(int j=0;j<v.p;j++)if(geo.component[label[f[S.rows[j]]]]!=u)throw logic_error("changed slot");
        }
        for(int j=0;j<int(S.targets.size());j++){
            auto&x=atoms[S.targets[j]];x.clear();
            int state=dir[u][j];
            if(record==1){
                x.append(S.targets[j]);
                dircount++;dirsum++;
                continue;
            }else{
                for(int i=0;i<S.dim;i++)if(pop(geo.mask[label[f[S.rows[i]]]]&state)&1)x.append(S.rows[i]);
            }
            if(!x.count||!state)throw logic_error("zero record");
            dircount++;dirsum+=x.count;dircost+=v.weights[state-1];
        }
    }
    void build_atoms(){
        if(!record)return;
        collection.clear();fill(group_of,group_of+k,-1);
        for(int j=0;j<k;j++){atoms[j].clear();atoms[j].append(j);}
        vector<int> pool;
        vector<pair<int,int>> ordered;
        for(auto&bucket:buckets)for(auto&slot:bucket.from){
            int id=collection.size();
            collection.push_back({slot,bucket.p,{}});
            for(int j=0;j<bucket.p;j++){
                int t=slot[j];group_of[t]=id;
                if(record==4)pool.push_back(t);
                else collection.back().targets.push_back(t);
            }
            if(record==4){
                auto &v=geo.parts[geo.component[label[f[slot[0]]]]];
                for(int cost:v.weights)ordered.emplace_back(cost,id);
            }
        }
        if(record==4){
            shuffle(ordered.begin(),ordered.end(),atomrng);
            stable_sort(ordered.begin(),ordered.end(),[](auto a,auto b){return a.first<b.first;});
            shuffle(pool.begin(),pool.end(),atomrng);
            if(ordered.size()<pool.size())throw logic_error("too few records");
            for(int i=0;i<int(pool.size());i++)collection[ordered[i].second].targets.push_back(pool[i]);
        }
        for(int id=0;id<int(collection.size());id++)refresh(id);
    }
    template<int D>inline void materialize(){
        for(int j=0;j<k;j++){
            auto&v=atoms[j];auto &y=expanded[j];
            if(v.count==1)for(int b=0;b<D;b++)y.w[b]=a[v.pos[0]].w[b];
            else for(int b=0;b<D;b++){
                U x=a[v.pos[0]].w[b];
                for(int l=1;l<v.count;l++)x^=a[v.pos[l]].w[b];
                y.w[b]=x;
            }
        }
        if(check)for(int j=0;j<k;j++){
            Bits x;for(int u=0;u<atoms[j].count;u++)x.flip(f[atoms[j].pos[u]]);
            for(int t=0;t<r;t++)if(expanded[j].at(t))x.flip(p[t]);
            verify(x,atoms[j].count+expanded[j].wt());
        }
    }
    void atom_output(const Bits &v,const array<U,8>& Y,int d,int cost){
        int rec[20],z=0;
        for(int b=0;b<8;b++){
            U y=Y[b];while(y){
                if(z>=20)throw logic_error("too many touched rows");
                rec[z++]=64*b+__builtin_ctzll(y);y&=y-1;
            }
        }
        if(z!=d||d==0)throw logic_error("inconsistent information weight");
        output(v,d,rec,cost);
    }
    void atom_sweep(){
        for(int j=0;j<k;j++){
            auto &v=expanded[j];auto&x=atoms[j];
            int value=v.wt()+x.count;checks++;atomic++;
            if(value<best||value<=tie_limit)atom_output(v,x.selector,x.count,value);
        }
    }
    template<int D>inline void atom_check(int u,int v,int x,int y,int i,int j){
        array<U,8> Y{};int d=0;
        for(int b=0;b<(k+63)/64;b++){
            Y[b]=atoms[u].selector[b]^atoms[v].selector[b]^atoms[x].selector[b]^atoms[y].selector[b];
            d+=pop(Y[b]);
        }
        if(!d){discard++;return;}
        if(d>20)throw logic_error("large information weight");
        arity[d]++;int w=d;
        for(int b=0;b<D;b++)w+=pop(expanded[u].w[b]^expanded[v].w[b]^expanded[x].w[b]^expanded[y].w[b]);
        if(w<best||w<=tie_limit){
            Bits z=expanded[u];z.add(expanded[v]);z.add(expanded[x]);z.add(expanded[y]);
            atom_output(z,Y,d,w);
            cout<<"F nav "<<bases<<" "<<checks<<" "<<i<<" "<<j<<" "<<((queries+bin(i-L)+j-L+1)<<way)<<char(10);
        }
    }
