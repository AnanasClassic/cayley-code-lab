    vector<vector<int>> edges;
    vector<int> variable;
    vector<float> msg,next_msg;
    float prior[N],posterior[N];
    int cycles=8,neg=3,passes=1,qual=0;
    void network(){
        for(auto &row:h){
            vector<int> e;
            for(int j=0;j<n;j++)if(row.at(j)){e.push_back(variable.size());variable.push_back(j);}
            if(e.size()<2)throw runtime_error("impulse requires at least two columns per row");
            edges.push_back(e);
        }
        msg.resize(variable.size());next_msg.resize(variable.size());
    }
    void bp(int* ids){
        iota(ids,ids+n,0);shuffle(ids,ids+n,moves);
        uniform_real_distribution<float> noise(-.42f,.42f);
        for(int i=0;i<n;i++)prior[i]=1.f+noise(moves);
        for(int j=0;j<neg;j++)prior[ids[j]]=j?(-4.f+noise(moves)):-25.f;
        fill(msg.begin(),msg.end(),0.f);
        copy(prior,prior+n,posterior);
        for(int t=0;t<cycles;t++){
            for(const auto& row:edges){
                float a=1000.f,b=1000.f;int minid=-1;unsigned sign=0;
                for(int e:row){
                    float q=posterior[variable[e]]-msg[e];sign^=unsigned(q<0);
                    float v=fabs(q);
                    if(v<a){b=a;a=v;minid=e;}else if(v<b)b=v;
                }
                for(int e:row){
                    float q=posterior[variable[e]]-msg[e];
                    float v=(e==minid?b:a);
                    float s=(sign^unsigned(q<0))?-v:v;
                    next_msg[e]=.25f*msg[e]+.75f*.78f*clamp(s,-8.f,8.f);
                }
            }
            msg.swap(next_msg);
            copy(prior,prior+n,posterior);
            for(size_t e=0;e<variable.size();e++)posterior[variable[e]]+=msg[e];
        }
        sort(ids,ids+n,[&](int a,int b){
            float x=posterior[a],y=posterior[b];
            return qual==1?x<y:fabs(x)<fabs(y);
        });
    }
    void basis_from(const int* ids){
        vector<Bits> rows=h;r=k=0;
        for(int x=0;x<n;x++){
            int c=ids[x],i=r;
            while(i<int(rows.size())&&!rows[i].at(c))i++;
            if(i==int(rows.size())){f[k++]=c;continue;}
            swap(rows[i],rows[r]);p[r]=c;
            for(int j=0;j<int(rows.size());j++)if(j!=r && rows[j].at(c))rows[j].add(rows[r]);
            r++;
        }
        for(int i=0;i<k;i++){
            a[i]=Bits{};
            for(int j=0;j<r;j++)if(rows[j].at(f[i]))a[i].flip(j);
        }
        ++bases;
    }
    void perturbations(){
        bool take[N]{};Bits v;int count=0;
        for(int i=0;i<k;i++)if(posterior[f[i]]<0){take[i]=true;v.add(a[i]);++count;}
        auto visit_trial=[&](Bits z,int w,int i,int j){
            if(w<=0)return;
            int value=w+z.wt();checks++;
            if(value<best){
                int y[N],t=0;
                for(int u=0;u<k;u++)if(take[u]^bool(i==u)^bool(j==u))y[t++]=u;
                if(t!=w)throw logic_error("inconsistent free weight");
                output(z,w,y,value);
            }
        };
        if(!count)return;
        visit_trial(v,count,-1,-1);
        for(int i=0;i<k;i++){
            Bits t=v;t.add(a[i]);int u=count+(take[i]?-1:1);
            visit_trial(t,u,i,-1);
            for(int j=0;j<i;j++){
                Bits y=t;y.add(a[j]);visit_trial(y,u+(take[j]?-1:1),i,j);
            }
        }
    }
